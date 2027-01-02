# Interfaces

What scripts, studies and agents can rely on when they drive `foehn`: the
command line, the exit codes and signals, the files a run writes, the
diagnostic codes and the engine API behind the command line. Everything
here is versioned: a file or a JSON object carries `format` and
`format_version`, and a change that breaks a reader raises the major
version. The case-file keys are in [keys.md](keys.md) (generated from the
code by `foehn schema --markdown`).

## Command line (D62, D80)

| Option | Effect |
|---|---|
| `--json` | One JSON object on standard output at the end (the result summary, the check report, the command's report or an error object). Log lines go to standard error. |
| `--quiet` | No log lines on the terminal (the files are written as usual). |
| `--set KEY=VALUE` | Changes one case key before the run, repeatable. The value is read as TOML (`--set fluid.viscosity=1e-3`, `--set 'time.adaptive=false'`); if it is not valid TOML it is taken as a string (`--set run.backend=cuda`). Applied in order, after the case file and before the validation. The overrides are recorded in the result and in the run record and survive a re-read of the case file (D40). |
| `--restart latest` | Continues from the newest restart file in the output directory: the largest step or iteration in the file wins, `restart.h5` wins a tie. No file is `RUN011`. |
| `--read-root DIR`, `--write-root DIR` | Confines the files of a run (D82): every file read (case, mesh, restart) must lie below a read root and the output directory below a write root. A path outside is `CASE007`. Without roots nothing is confined. |
| `--check` | Validates the case, checks the boundary conditions and estimates the run (D81) without running it. Exit code 0 when the case can run, 1 when it has an error. |
| `foehn schema` | The JSON Schema of the case file (draft 2020-12, with `x-unit` and `x-runtime`). `--markdown` prints the key reference instead. |
| `foehn materials [NAME]` | The built-in material database (D94): every material with its density and viscosity at `--temperature` (K, default 293.15) and `--pressure` (Pa, default 101 325), or one material with its forms, data range and sources. With `--json` one object (`foehncraft.materials`). |
| `foehn case resolve CASE` | The case the way a run reads it: defaults filled in, `--set` overrides applied, as TOML (the `case.resolved.toml` of a run); with `--json` one object (`foehncraft.resolved`). |
| `foehn diag codes` | The diagnostic codes below with their severity and meaning; with `--json` one object (`foehncraft.codes`). |
| `foehn expression SOURCE` | Compiles an expression (D53) with `[constants]` and `[tables]` of `--env FILE` and evaluates it at each `--point x,y,z,t`; `--allowed` names the variables it may use (default `xyzt`). |
| `foehn commands` | The catalogue of the tool registry (D196) as JSON (`foehn.tool-catalogue`); `--markdown` prints [tools.md](tools.md). |
| `foehn call ID` | Runs a tool from JSON (`--input FILE`, `-` for standard input, default no fields) and prints the result envelope; see [Tool registry](#tool-registry-d196). |
| `foehn run --script FILE` | Replays the tool calls of a journal or a run record in order (`--keep-going` past a call that ends differently from its record); exit 1 when one does; see [Journal and replay](#journal-and-replay-d197). |
| `foehn mcp --read-root DIR --write-root DIR` | Serves every tool to an assistant as an MCP server on standard input and output (L18); refuses to start without both roots; see [MCP server](#mcp-server-l18) and [agents.md](agents.md). |
| `foehn post derive CASE` | Writes the fields with derived fields (D72) from a restart file of the case (`--restart`, default `latest`), the file the run writes with `[output] derived` at that iteration or step (byte for byte). `--fields a,b` picks the fields (default `output.derived`, or all), `--file` the output (default `derived.vtkhdf`, `derived_<N>.vtkhdf` for `restart_<N>.h5`, next to the restart file). `--set`, `--out`, `--read-root` and `--write-root` as for `flow`. |
| `foehn post timing DIR` | Where the wall time of a flow run goes, also while it runs: seconds per phase, busy cores, slow iterations, and the settings that help (tool `post.timing`; reads `timing.json` of the output directory `DIR`). |

## Exit codes (D64)

| Code | Status | Meaning |
|---|---|---|
| 0 | `finished` | The run ended as planned and every check of the case passed. |
| 1 | `error` | The case could not be read or run, or the solver failed: diverged (`RUN014`, with the divergence report below), a file could not be written. |
| 2 | `failed-checks` | The run ended, but a check failed: not converged (`RUN006`), an order, error, reference or benchmark band, a mass balance (`RUN007`). |
| 3 | `stopped` | Stopped on request before its end: the `.stop` file, a signal, a limit of `[run.limits]`, or an exceeded balance tolerance with `[balance] action = "stop"` (`BAL001`). The restart file and the output of the last iteration or step are written; `--restart latest` continues bitwise as if the run had not stopped. |

## Signals (D64, unix)

| Signal | Effect |
|---|---|
| `SIGUSR1` | Writes `restart.h5` after the current iteration or step; the run goes on. |
| `SIGTERM`, `SIGINT`, `SIGUSR2` | Stops after the current iteration or step with the restart file and the final output (exit 3, `RUN002`). |
| second `SIGINT` | Ends at once (exit 3) without writing anything more. |

A batch system that sends SIGTERM before it kills a job (or SIGUSR2 a set
time before the end) thus gets a clean stop that the next job continues
with `--restart latest`.

## Limits (D83)

`[run.limits]` stops a run with exit code 3 when it reaches a budget:

| Key | Unit | Code |
|---|---|---|
| `max_wall_time` | s | `RUN003` |
| `max_steps` (transient) | | `RUN004` |
| `max_iterations` (steady, outer iterations) | | `RUN004` |
| `max_output` (bytes in the output directory) | B | `RUN005` |

The limits may change during a run (a re-read of the case file, D40).

## Files of a run

| File | Format | Contents |
|---|---|---|
| `result.json` | `foehncraft.result` | The result summary (D62): status, exit code, stop, overrides, provenance, diagnostics, one entry per solve (mesh hash, iterations, residuals, mass imbalance, boundaries, coefficients, errors, transient summary, the last values of the `[[monitor]]` tables as `monitors`, D425), observed orders, the discretisation uncertainty of a sweep of three or more meshes or time steps (`uncertainty`, D67: per quantity the values, ratios, order, extrapolated value, band, GCI and verdict), the search for the first layer height with `[immersed.layers] y_plus` (`layer_height`, L13 stage 3g: the y⁺ asked for, the first guess, every look with height, iterations, mean, 95 % and largest y⁺, the height used), the output files with sizes and SHA-256 hashes, and `limitations` (D199: `code` LIM001 to LIM006, `feature`, `message`; below). No timings: two identical runs give the same bytes. |
| `run.jsonl` | `foehncraft.run_record` | The run record (D69), one JSON object per line, flushed at every log line, so it can be followed while the run goes on (`tail -f`). |
| `flow.log`, `flow.md`, `flow.json` | | The log and the report for people, with timings. |
| `fields.vtkhdf`, `fields_N.vtkhdf` | VTKHDF 2.x | Fields, with the root attributes `foehncraft_format`, `foehncraft_format_version`, `foehncraft_version`, `case`, `units` and `step`/`time` or `iteration`. The derived fields of `[output] derived` (D72) are cell datasets of the `internal` block, as the passive scalars (`[scalars.<name>]`, one dataset per scalar under its name, and `<name>_error` with an `exact` solution); the wall shear stress and y⁺ are cell datasets of the boundary blocks (one value per boundary face, zero off walls). `units` names every dataset. |
| `timing.csv` | CSV with the D75 header | One row per outer iteration or time step: wall time, seconds per phase (`other` is what the clocks of the solver do not cover: output, monitors, radiation, chemistry), iterations, full setups and refreshes of the pressure multigrid, and on Linux the busy cores and the memory pages read back from the disk. The numbers depend on the machine, so two runs never have the same file. |
| `timing.json` | `foehncraft-timing` 1 | The analysis of the last iterations or steps (all of them up to 4000): seconds and share per phase, median, busy cores, slow iterations, and `findings` with `id`, `finding`, `advice` and `fix` (`--set` values). Written with the log, at most every half minute, and at the end. |
| `derived.vtkhdf`, `derived_N.vtkhdf` | VTKHDF 2.x | Written by `foehn post derive`; the same layout and attributes as `fields.vtkhdf`. |
| `restart.h5` | Foehncraft restart | With `foehncraft_version` and `units`; transient files carry the attribute `dt_prev2` (the step before the last; read as 0 from older files) and, with the error estimate of the time step (D65), the datasets `u_old2_x`, `u_old2_y`, `u_old2_z`, and with a convective outlet (D29) the old boundary velocity `ub_old_x`, `ub_old_y`, `ub_old_z`; optional datasets `point_id`, `points_x`, `points_y`, `points_z` and `volume_<k>` for meshes that move (D91), left out for fixed meshes; with a motion bundle the attribute `motion_epoch`, the epoch whose mesh the state is on (engine stage EN1); with a variable density (stage 7c) of a time-dependent run the datasets `density`, `density_old_0`, `density_old_1` and the attributes `density_p0`, `density_p0_old`, `density_mass` (units in `density_units`), without which such a run is not continued (ENE006); with the all-speed form (`[energy] density = "compressible"`, step 33 stage AS4c) the attributes `all_speed` (1), `all_speed_mass_start` (the mass of the start state, kg) and `all_speed_multigrid` (1 set up, 0 the last setup failed, −1 none), the datasets `all_speed_p_old` and `all_speed_k_old` per cell (the pressure relative to the operating pressure, Pa, and ½\|u\|², J/kg, at the start of the last time step; none in a steady run), `all_speed_shock_flux` per face (the shock part of the mass flux with `flux = "hybrid"`, kg/s), in a steady run with the hybrid flux `all_speed_shock_kappa` and `all_speed_shock_watched` per face with the attribute `all_speed_shock_hold` (the iteration from which the blending is held, −1 for none, the lowest residual of the watched stretch, the iterations since it fell), `all_speed_inflow_mach` per boundary face (the Mach number of the inflow through total-pressure boundaries) and `all_speed_amg_matrix` (the pressure matrix of the last multigrid setup), units in `all_speed_units`; a file without the attribute `all_speed` is not continued by the all-speed form (CMP001), and a steady file starts a time-dependent run; on several ranks (stage AS4d) the section is gathered into the order of the whole mesh like the fields, so the file is that of one rank and a run on any number of ranks continues it. |
| `*.csv` | `foehncraft-<kind>` version 2 | Residuals, history, forces, probes, boundaries, wall and line data and every other table, each with a TOML header in comment lines (below). |
| `events.csv` | `foehncraft-events` version 2 | Runs on a motion bundle that pass an event (engine stage EN1): one row per hand-over between two epoch meshes: `event,step,time,crank_angle,from,to,cells_from,cells_to,rows,pairs`, the closure of the transfer file `closure_rows,closure_columns,closure_moments,closure_identity`, `levels` (time levels handed over), `limited_velocity,limited_density`, `faces_kept,faces`, then before and after the event `volume_*`, `mass_*`, `momentum_x_*` to `momentum_z_*`, `kinetic_*`, `<scalar>_*` (Σ ρ φ V) and `p0_*`, the flux repair `continuity_before,continuity_after,repair_iterations,kept_flux_change,boundary_flow`, and the seals of valves that the event closed or opened, `seals_closed,seals_opened` (names joined by `;`, engine stage EN2). The same rows are `transient.mesh_motion.events` of `result.json`. |
| `engine.csv` | `foehncraft-engine` | Runs on a motion bundle with `[engine.cylinder]` (engine stage EN3): the gas in the cylinder at the start and at every step of `output.history_every`: `step,time,crank_angle,volume,pressure,mass,temperature,kinetic_energy,turbulent_energy`, the ratios `swirl_ratio,tumble_ratio,cross_tumble_ratio` with the angular momenta `*_momentum` and the moments of inertia `*_inertia` behind them, and `closed` (1 while every valve of the cylinder is closed). The header has `engine_speed` (rev/min), `start_angle` and `cycle_angle` (degrees). |
| `engine_report.json` | | Written by `foehn engine report` (tool `engine.report`), `format_version` 1.0: the cycles (work, mean effective pressure, strokes, masses, swirl and tumble), the closed periods (trapped mass, polytropic exponents), the statistics over the complete cycles, the phase averages of the fields, and notes on what is left out. |
| `engine_cycles.csv` | `foehncraft-engine_cycles` | Written by `foehn engine report`: the mean cycle, one row per angle with the mean and the standard deviation over the cycles of every quantity of `engine.csv`. |
| `fields_mean_<angle>.vtkhdf` | VTKHDF 2.x | Written by `foehn engine report`: the fields of the same crank angle averaged over the cycles, `<field>` and its root mean square deviation `<field>_rms`, and `cyclic_energy`; root attributes `crank_angle` and `cycles`. |
| `balance.csv` | `foehncraft-balance` | The conservation ledger (D88, D89, below): one row per time step (every `output.history_every`) or per balance table of a steady run and its final state. |
| `les_interface.csv` | `foehncraft-les_interface` | Large-eddy simulations with `[vof]` (step 38, LM3): one row per time step, `step,time,interface_area` (∫\|∇α\| dV), `surface_energy` (σ times that area, J), `subgrid_energy` (∫ρ k_sgs dV, J), and the power (W) that the subgrid surface tension and the weight of the subgrid mass flux give to the subgrid motion, `subgrid_tension_power,subgrid_weight_power`; a part the case does not have is empty or 0. |
| `heat.csv` | `foehncraft-heat` | Transient runs with the energy equation (stage 7d6): one row per time step (every `output.history_every`), `step,time,conduction,convection,source,storage`, with crystals or a cure `released` (the heat they set free, W), with two fluids that neither boil nor freeze `volume_heat` (the heat, from 298.15 K on, of the volume that leaves inside the cells: gas through venting walls, melt that shrinks; negative), the heat stored per region `<region>_storage` (`fluid` first), the heat flow into the fluid through each interface `interface-<region>_heat`, the heat flow into the solid (or fluid) through every wall with a `[boundary.<name>.energy]` table `<name>_heat` (conjugate cases), `imbalance` (conduction + convection + source + released + volume_heat − storage, W) and `relative` (over the largest heat flow). |
| `monitors.csv` | `foehncraft-monitors` version 2 | Runs with `[[monitor]]` (D425): `iteration` (steady, every outer iteration or every `[monitors] every`) or `step,time` (transient, every `output.monitor_every` steps or at `monitor_interval`, or every `[monitors] every`), then one column per monitor under its name; a force as `<name>.x`, `.y`, `.z` and with `parts = true` `.pressure_x` … `.viscous_z`. The header gives the unit, the label and the group `monitor` of each column. The last row is `solves[].monitors` of `result.json` (`name`, `unit`, `value` per column). Sums are exact (D84): the same bytes on any thread count and over a restart. |
| `radiation_walls.csv` | `foehncraft-radiation_walls` version 2 | Runs with `[radiation]` (step 35, BFB-3): one row per boundary face the radiating gas sees (walls, faces against cells that do not radiate, openings; not the symmetry and wedge planes), `boundary,x,y,z,area,temperature,emissivity,absorbed,emitted,net`: the surface temperature of the last radiation call (of the surroundings for an opening), the running mean of the absorbed radiation (with `[radiation] conserve` times the `scale` of the last energy solve), the emission at that temperature and the net flux into the surface, all in W/m² (an opening: what passes out through it, and what its surroundings send in). The net flux times the area, summed over a boundary, is, for a wall at a fixed temperature or an opening, its `thermal radiation` row of the ledger, and without `conserve` also that boundary's `net` in `radiation.walls` of `result.json` (the mean of the last call). |
| `balance.svg` | SVG | Bars of the kinetic-energy terms at the end: of the final state (steady, W) or over the run (transient, J). `tools/plot/balance_chart.py` draws the time histories of a transient `balance.csv`. |
| `spray.csv` | `foehncraft-spray` | Runs with `[spray]` (SP1, D265): one row per time step, the mass book (`parcels`, `injected_kg`, `in_flow_kg`, `deposited_kg`, `escaped_kg`, `lost_kg`, `lost_parcels`, `rebounds`, `substeps`), the centre of mass of the liquid in the flow `com_x`, `com_y`, `com_z`, its Sauter diameter `d32_m`, and per injector `<name>.parcels`, `<name>.in_flow_kg`, `<name>.penetration_m` (the length within which `[spray] penetration_fraction` of its liquid lies, along the injector axis or radial) and `<name>.farthest_m`. |
| `spray/parcels_N.vtkhdf` | VTKHDF 2.x PolyData, `foehncraft.parcels` | The parcels of step N as vertices: point fields `velocity`, `diameter`, `droplets` (droplets per parcel), `age`, `parcel_id`, `injector` (the index of the injector in the order of the case) and `parcel_number` (the running number of the parcel within its injector, the low 48 bits of the identity, exact as a double where `parcel_id` of the fog slot 65535 is not); root attributes `case`, `step`, `time`, `liquid`, `liquid_density`, `parcels`, `units`. Read by `foehncraft.read_parcels` and `foehn call post.droplets`. |
| `datums.csv` | `foehncraft-datums` | Runs with `[[datum]]` (SP1b, D262 to D267): one row every `output.monitor_every` steps and at the end, the column group `<datum>.<quantity>` of every datum. Surfaces: `area`, `mass_flow` (along the datum's direction), `volume_flow`, `momentum_flow_x/y/z`, area averages `velocity_*_area`, `pressure_area`, `<scalar>_area` and mass-flow averages `<scalar>_mass`, and for a cut plane `cut_error` (relative difference to the same plane moved to the faces); volumes: `volume` and `*_volume`. With sprays: `liquid_kg_pos`, `liquid_kg_neg` (cumulative mass through the surface each way, from the crossing records, the same bits on any thread count), `liquid_rate` (net over the interval), `crossings`, `d10`, `d32`, `dv50` of the interval; volumes `liquid_kg` and `parcels`. The units are in the TOML header. |
| `spray_hist_<datum>.csv` | `foehncraft-spray-histogram` | Runs with sprays and datums: per interval and bin `d_lo`, `d_hi`, `droplets`, `mass` of the crossings (surfaces) or the parcels inside (volumes); bin −1 and bin `bins` hold what lies below and above the histogram. `[[datum]] histogram` sets the bins (default 40 logarithmic bins from 1 µm to 1 mm). |
| `series.json` | `foehncraft.series` | Transient runs (D268): one entry per output step, `{"step", "time", "files": {"fields": …, "parcels": …}}`, paths relative to the folder, sorted by step, rewritten through a temporary file after every output so a running case can be followed; a restart keeps the entries before its first step. The time player of MurmelCraft reads it. |
| `case.read_toml_N.toml` | TOML | The settings in force after a re-read (D40). |
| `divergence.md`, `divergence.json` | `foehncraft.divergence` | After a divergence (D63, below): the report for people and for programs. |
| `divergence.vtkhdf` | VTKHDF 2.x | The failing cells and three layers of neighbours as a mesh of their own, with the failed fields, the last valid fields, `divergence_layer` (0 failing, 1–3 neighbours) and the global `cell_id`. |
| `fields_last_valid.vtkhdf` | VTKHDF 2.x | After a divergence: the fields of the last valid iteration or step (`last_valid_restart.h5` holds the same state). |
| `last_valid_restart.h5` | Foehncraft restart | After a divergence: the restart file of the last valid iteration or step. That state is finite, but it can already be far off, so `restart.h5` and `restart_<N>.h5` of the run stay as they are and `--restart latest` takes one of those, never this file; name it to continue from it. |

### Rows of `run.jsonl`

| `type` | Fields |
|---|---|
| `header` | `format`, `format_version`, `case`, `date`, `provenance`, `threads`, `overrides`, `case_file`, `settings` (the resolved case) |
| `iteration` | `iteration`, `momentum` (3), `continuity`, `bicgstab` (3), `cg`, `scalars` (one residual per passive scalar), `turbulence` (residuals of k and ω or ε, empty when laminar), `turbulence_floors` (cells where the positivity floor of k and ω or ε acted) |
| `step` | `step`, `time`, `dt`, `cfl`, `momentum` (3), `continuity`, `outer`, `cg`, `scalars`, `turbulence`, `turbulence_floors`; with the error estimate of the time step (D65) also `error`, the estimated local error over the tolerance; with the energy equation also `heat` (the row of `heat.csv`: `conduction`, `convection`, `source`, `storage`, `storage_regions`, `imbalance`, `relative`, and `interfaces`, the heat flow of each interface and of each wall with an energy table in the order of `heat.csv`) |
| `columns` | (1.1) `table` (`iteration` or `step`), `first` (name of the counter column), `columns`: per column `id`, `name`, `group`, `unit`; one row per table, before its first `table_row` |
| `table_row` | (1.1) `table`, `index` (iteration or step), `values`: column id to value (a number, `null` for a column without a value, a string for NaN or Inf; an extreme carries `{"cell", "x"}`) |
| `section` | (1.1) `title`, `rows` with `label`, `value`, `unit`: one framed block of the log (files, run control, mesh, fluid, settings, boundaries, balances, results, run time) |
| `event` | `code`, `severity`, `message`, `at` (iteration or step); a change by `[[schedule]]` (`RUN015`) also has `key`, `old`, `new` (1.1) |
| `balance` | `iteration` (steady) or `step` and `time` (transient), `mass_outflow`, `mass_relative`, `kinetic_energy`, `storage`, `boundary_power`, `body_force_power`, `viscous_dissipation`, `numerical_dissipation`, `numerical_relative`, `pressure_dissipation`, `scheme_dissipation` |
| `balance_run` | the same fields for the whole transient run (time integrals: kg, J) |
| `budget` | (1.1, D198) after the header: `iterations` (steady: the iteration budget with `iterations`, `source`, `diagnose_at`, `diagnosis`), `estimate` (the D81 estimate: `cells`, `wall_time`, `cell_hours`, `gpu_hours`, `output_bytes`) and, with a study budget, `study` (`ledger`, `runs`, and per budget `cell_hours`, `gpu_hours`, `output`: `budget`, `spent`, `remaining`, `estimate`, `fits`) |
| `diagnosis` | (1.1, D198) a steady run at `[run.limits] diagnose_at` that has not converged: `iteration`, `window`, `budget`, `tolerance`, `controlling` (equation with the largest residual), `verdict` (`on-track`, `slow`, `stalled`, `rising`, `oscillating`), `equations` (per equation `equation`, `residual`, `decades_per_1000`, `scatter`, `trend`, `tolerance_at`), `advice` |
| `spend` | (1.1, D198) with a study budget, before `result`: `cell_hours`, `gpu_hours`, `output_bytes` of this run, as written to the study ledger |
| `timings` | `seconds`, `cells`, `steps`, `ns_per_cell_step`, `solves` (per solve: `mesh`, `device`, `timings`, `ns_per_cell_iteration`, `ns_per_cell_step`) |
| `result` | `result` (the object of `result.json`) |
| `end` | `status`, `exit_code` |

A reader skips a `type` it does not know; new types and new fields do not
raise the major version.

### Self-describing files (D75, CSV header version 2 of D425)

Every CSV table (`foehncraft-<kind>`) starts with a block of `#` lines.
Taking the leading `# ` (or `#`) off each line before the column header
row gives valid TOML; a comment inside the block is written `## text`.
Then come the CSV header row and the data rows, plain CSV for Excel,
pandas and gnuplot:

```
# format = "foehncraft-history"
# version = 2
# foehncraft = "1.8.0"
# case = "cylinder_re100"
# solve = "transient"
# index = "step"
#
# [columns]
# step       = { role = "index", label = "Time step", group = "index" }
# time       = { role = "time", unit = "s", label = "Simulated time", group = "time" }
# momentum_x = { unit = "-", label = "x-momentum residual (scaled)", group = "residual", scale = "log" }
# cg         = { unit = "-", label = "CG iterations of the pressure correction", group = "linear" }
step,time,momentum_x,cg
1,1e-2,3.2e-1,14
```

- Top-level keys: `format`, `version` (2 for every table), `foehncraft`
  (the version that wrote it), `case`, `solve` (`steady` or `transient`;
  absent where the table does not say), `index` (the name of the first
  column: `iteration`, `step`, or the row key of a table of the final
  state such as `boundary` or `s`), and for a table of the final state the
  `iteration`, or the `step` and `time`, of the state it holds. Some
  tables add `about` (plain words).
- `[columns]`: one entry per CSV column, in the order of the header row,
  keyed by the exact header text (quoted when it holds a dot or another
  character TOML needs quoted). Fields: `unit` (SI text, `-` dimensionless,
  left out for counters, names and mixed units), `label` (plain words),
  `group` (`index`, `time`, `residual`, `linear`, `balance`, `heat`,
  `force`, `probe`, `monitor`, `field`, `geometry`, `wall`, `boundary`,
  `spray`, `phase`, `chemistry`, `fog`, `moisture`, `cycle`, `event`,
  `statistics`, `scalar`, `circuit`), `role` (`index` for the first column,
  `time` for the simulated time) and `scale = "log"` (an axis hint, on the
  residuals).
- The units a column may give are the list `csvhead::UNITS`
  (crates/foehncraft-flow/src/csvhead.rs); the descriptions of all tables
  come from the rules of that one module, and the contract test
  `crates/foehncraft-flow/tests/csv_header.rs` checks every table of a set
  of example runs: TOML, `[columns]` against the header row (count, names,
  order), known units, a rule for every column.
- No dates, host names or timings (D84).
- Version 1 (before 1.8, D75) had two lines,
  `# format foehncraft-<kind> 1; Foehncraft <ver>; case <name>[; iteration N | step N; time T s]`
  and `# units: <free text>`. Python `foehncraft.read_header` (and
  `Result.header`) reads both versions; `read_csv` skips the `#` lines of
  either.

### Reading flow.log (D425)

`flow.log` is written for people, but its tables can be read by a program
(the MurmelCraft run monitor does when a run has no table files yet). The
line ` %FOEHN-I-LOG, table layout 1` follows the banner; layout 1 is:

1. A table starts at a line whose first word is `Iter` (steady) or `Step`
   (transient): the row of column names. The line above it holds the group
   titles (`-- scaled residuals ---`). A new `Iter` or `Step` line replaces
   the columns (the header is printed again every `[log] header_every`
   rows and when `log.columns` changes, D214).
2. A row is a line whose first word is a whole number (the iteration or
   step) below such a header. Its values hold no spaces: numbers (`7.07E-01`,
   `5.0000E-04`, `0.425`, `21`) or `-` for a value the run does not have at
   that row. Split it at runs of spaces.
3. The columns are right-aligned: a value ends at the same character as its
   column name. The name of a column is the header text between the end of
   the previous value and the end of its own, trimmed; so a name may hold a
   space (`Time [s]`, `Torque rotor`).
4. At `[log] detail = "full"` a transient log prints, for each logged step,
   a table of its outer iterations, headed `Outer`, between the step rows.
   Its rows end at the next blank line and belong to no step table.
5. Every other line is not a row and does not end a table: frames (lines in
   `*`), messages (` %FOEHN-<severity>-<FILE>, text`), `balance` lines, blank
   lines.

The values are rounded to the digits printed (`[log] digits`); the table
files hold them in full. `run.jsonl` names every column by its full id
(`columns` rows, D214), so `monitor.lid_force` stands where the log prints
`lid_force`. The test `crates/foehncraft-flow/tests/log_tables.rs` reads
logs this way and compares them with the table files. A layout that breaks
a rule above gets the next number.

### Byte-identical output (D84)

Two runs of the same case with the same build give byte-identical files,
on any thread count and on CPU and GPU (D31), except the measured files
`flow.log`, `flow.md`, `flow.json`, `run.jsonl`, `timing*.csv` and
`timing*.json`, which hold timings.
`result.json` holds nothing measured and is identical too; it lists every
other output file with its size (`bytes`) and BLAKE3 hash (`blake3`;
`sha256` in results of format 1.x, before 2026-11-24, and from a build
without the feature `blake3`, which the C-free build of D87 leaves out). BLAKE3 hashes a
file of many gigabytes in pieces on every core: SHA-256 took 17 s for a
5 GB file on a CPU without SHA instructions. HDF5 files are written
without object timestamps. Dates (in reports and in `run.jsonl`) come from
`SOURCE_DATE_EPOCH` when it is set.

## Conservation ledger (D88, D89, D90 part 4)

Every run books mass and kinetic energy. Per quantity: the storage (time
derivative of the integral over the domain), the boundary terms per boundary,
the volume sources, and the imbalance, relative to the largest term:

| Term | Mass (kg/s) | Kinetic energy (W) |
|---|---|---|
| storage | 0 (constant density) | (Kⁿ⁺¹ − Kⁿ)/Δt, K = ∫ ½ρ\|u\|² dV |
| boundary, per boundary | mass flow out | viscous work in, Σ (μ∇u·S)·u_b; convected out, Σ ṁ ½\|u_b\|²; pressure work out, Σ p_b u_b·S |
| sources | | body force, ∫ f·u dV |
| sinks | | viscous dissipation of the discrete viscous operator (converges to ∫ μ∇u:∇u dV) |
| imbalance | net outflow | numerical dissipation = boundary + sources − viscous dissipation − storage |
| of it | | pressure part: boundary pressure work − Σ u_P·∇p_P V_P (the momentum rows hold the pressure as the volume source −∇p_P V_P), the discrete −∫ p ∇·u dV of the cell velocities; scheme part: the rest, of the convection and time schemes |

The second law asks that the numerical dissipation is not negative (D90
part 4). The pressure part is the dissipation of the momentum
interpolation of the face fluxes; on distorted cells it holds a
consistency error of either sign that falls with the mesh. Transient runs
use the trapezoidal rule for the kinetic-energy rates over a step, the
mass flows at the end of the step (the discrete continuity equation holds
at the new level), and add a ledger of the whole run (time integrals, kg
and J, from the start or the restart). All sums are pairwise sums in a fixed
order (D31). `[balance]` sets the cadence and the tolerances:

| Key | Default | Meaning |
|---|---|---|
| `every` | 0 | The full table in the log every N iterations or steps (0: at the end). Transient runs also log one compact line with every progress line. |
| `tolerance_step` | 1e-8 | Relative mass imbalance of a step, or of the final steady state: `BAL001`. |
| `tolerance_run` | 1e-4 | Relative mass imbalance over the run: `BAL002`. |
| `tolerance_energy` | 1e-2 | Numerical dissipation below −tolerance relative to the largest term, of the final steady state or over the run: `BAL003`; a transient step below it counts as negative. The first-law balance of the domain (less its numerical dissipation) or of a region above it: `BAL004`. |
| `action` | `warn` | `stop` ends a transient run at the step with exit code 3. |

`balance.csv` columns: `step,time` (transient) or `iteration` (steady),
then `mass_outflow,mass_relative,kinetic_energy,storage,boundary_power,
body_force_power,viscous_dissipation,numerical_dissipation,numerical_relative,
pressure_dissipation,scheme_dissipation`; with the energy equation then
`E_in,E_out,E_source,E_work,dE_dt,first_law_balance,first_law_relative,
E_source_reaction,E_source_radiation` (the first-law summary of the domain,
W, the last two the parts of `E_source` from the heat release of reactions
and from thermal radiation in the volume; empty on the intermediate rows of
a steady run). A large-eddy simulation adds `subgrid_dissipation`, the part
of the viscous dissipation that the subgrid viscosity makes, and with `[vof]`
`subgrid_dissipation_interface`, the part of that in the cells that hold both
fluids.
`result.json` carries per solve `balance`: `last` (the final state or the
last step, with the terms per boundary), `run` (transient), `steps`,
`negative_steps` (steps whose numerical dissipation is below
−`tolerance_energy`:
a health number, not an error) and `largest_mass_relative`.
Each balance also carries `ledger` (D119): one entry per account
(`mass`, `kinetic energy`, with the energy equation `thermal energy`, and
the accounts a module books) with `quantity`, `unit`, `region`, `content`,
`storage`, `boundary`, `contributions`, `imbalance`, `relative` and the
`terms` (`name`, `kind` = `boundary`/`source`/`dissipation`/`exchange`/
`part`, `boundary`, `pair`, `value`), and `pairs` (`pair`, `residual`), the
sum of the two sides of every exchange pair. The thermal account is in
`last` only; in a conjugate case `last` also has a thermal account per
region, its interfaces as exchange terms (`interface heat`, pairs from
3001), and the domain's account lists each interface as two `internal`
terms that do not close it.
With the energy equation `balance` also carries `first_law` (of `last`, W)
and, in a transient run, `first_law_run` (J): per entry `region` (`domain`
first, then the regions of a conjugate case), `energy` (`total` for the
domain: thermal plus kinetic; `thermal` for a region), `unit`, `e_in`,
`e_out` (both ≥ 0), `e_source`, `e_reaction` and `e_radiation` (the parts
of `e_source` from the heat release of reactions and from thermal
radiation in the volume, zero without them), `e_work`, `storage`,
`balance` (E_in − E_out + E_source + E_work − dE/dt), `relative`,
`numerical_dissipation` (of the kinetic energy, part of the domain's
balance) and `rows` (`group` = `in`/`out`/`source`/`work`/`storage`/
`internal`, `name`, `boundary`, `value`): every row is a term of a ledger
account. In a reacting flow the heat release of the reactions is the
source row `reaction heat release`, apart from `heat sources` (q''' of the
case, Φ, dp₀/dt). The run sums the heat
balances of the `[output] history_every` steps. Both are additive.
With the all-speed form (`[energy] density = "compressible"`, step 33,
stage AS4) the entry of the domain has `conservative: true` and is the
first law of the conserved total energy, enthalpy + kinetic energy − pV:
the work rows are `work on the moving wall` (the pressure on the faces of
a boundary that moves with the mesh) and `viscous work`, each with its
`boundary`; the rows through the boundaries are `conduction`, `convected
enthalpy` and `kinetic energy convected`; the storage rows are `enthalpy`,
`kinetic energy` and `pressure, −p V`; a real gas (stage AS4b) adds the
storage row `real-gas enthalpy departure` and, per boundary, `real-gas
enthalpy departure convected` (h − h^ig of the cubic equation of state);
with a species mixture (stage AS7) the `enthalpy` rows are those of
h_s(T, Y), with the composition of each time level, and the heat the
reactions release comes in as the row `reaction heat release`;
the `internal` rows `viscous
dissipation, kinetic to heat` and `numerical dissipation, kinetic to
heat` stay inside the total and are not summed (`numerical_dissipation`
is zero), and so does `exchange between the parts, Σ |q| V`: what the
cells move between enthalpy, kinetic energy and pV, summed without sign.
`relative` is measured against the largest of the groups, of the storage
rows and of that exchange (in a sound wave the compressed and the
expanding cells cancel in every other row). The heat balance of the
temperature (`scalars[].energy`) then has `total_energy`: the `source` of
the total energy in the temperature equation, `exchange` (Σ |q V| of the
same source over the cells) and the parts `pressure_storage`,
`kinetic_storage`, `enthalpy_levels`, with a real gas
`departure_storage`, and, per entry of `boundaries`, `wall_work`,
`kinetic_flow`, `viscous_work` and with a real gas `departure_flow` (W;
one rank).

## Divergence report (D63)

When a residual of an outer iteration or corrector is not finite, or a
linear solver breaks down, the run puts the state of the last valid
iteration or step back (kept as a device copy of u, p and ṁ before every
iteration or step) and writes `fields_last_valid.vtkhdf`,
`last_valid_restart.h5` of
that state (a transient restart continues, not bit-identically: the old
gradients of the deferred corrections are those of the last valid level),
`divergence.vtkhdf`, `divergence.md` and `divergence.json`, then ends with
exit code 1 and `RUN014`, whose fix is the one of the most likely cause.
`divergence.json` (format `foehncraft.divergence`, version 1.0):

| Key | Contents |
|---|---|
| `kind`, `at`, `done`, `time`, `time_step` | steady or transient, the failed iteration or step, the iterations or steps before it, the time and step of the last valid state |
| `first_variable` | `velocity` (the momentum predictor failed) or `pressure` |
| `residuals` | of the failed iteration or corrector (zero when a linear solver broke down before they were complete) |
| `failing_cells`, `failing_criterion`, `cells` | the count, what made them fail, and the first 20 by global ID with rank, centroid, failed velocity and pressure, last valid speed |
| `nearest` | the cell nearest to failing in the last valid state: largest Courant number (transient) or speed (steady), and its distance to the failure |
| `causes` | most likely first: `code` (`DIV001` time step, `DIV002` relaxation, `DIV003` cell quality, `DIV004` boundary condition, `DIV005` initial state, `DIV006` linear solve), `score` 0–1, `evidence`, `advice` and `fix` (`--set` arguments) |
| `files` | the files written |

The bounded quantities of later models (turbulence, species, volume
fractions) get range warnings at the progress lines with those models;
the laminar flow has none.

## Provenance (D85)

The `provenance` object in `result.json`, in the header of `run.jsonl` and
in `foehn info --json`: `version`, `commit` (`-dirty` with uncommitted
changes), `features`, `backends`, `backend`, `platform`, `cpu`, `gpu`,
`ranks`, `gpus`, `reproducible_mode`, `case_hash` (the SHA-256 of the
resolved case without `run.threads`, `run.backend`, `run.ptx` and
`output.directory`, which do not change the results, with the contents of
the profile and expression tables and the resolved property program),
`properties_hash` (the SHA-256 of the resolved property program of D94
alone) and `materials_database` (the SHA-256 of the built-in material
database). Two results with the
same `case_hash` and `commit` are comparable bit for bit.

## JSON objects of the command line

| `format` | From |
|---|---|
| `foehncraft.result` | `foehn flow --json` (also `result.json`) |
| `foehncraft.check` | `foehn flow --check --json`: `case_file`, `ok`, `diagnostics`, `estimate` (cells, faces, steps, host and device memory, output bytes and files, wall time and its basis) |
| `foehncraft.error` | any command with `--json` that fails before a run: `command`, `exit_code`, `diagnostics` |
| `foehncraft.info` | `foehn info --json` |
| `foehncraft.command` | the other commands with `--json` (`mesh`, `scalar`, `poisson`, ...): `command` and the report; `post derive`: `file`, `restart`, `cells`, `iteration`, `step`, `time`, `derived`, `datasets` |
| `foehncraft.divergence` | `divergence.json` after a divergence (above) |
| `foehn.adjoint` | `adjoint.json` of `foehn adjoint` and the output of the tool `adjoint.solve` (L17): `cells`, `primal` (iterations, residual, the residuals of the Newton steps), `objectives` (per monitor `value`, `gradient` with `parameter`, `derivative` and `relative`, `converged`, `iterations`, `residuals`), `limitations`; keys on the [tools page](tools.md#adjointsolve) |
| `foehn.adjoint-check` | `foehn adjoint --check --json` and the tool `gradient.check`: `comparisons` (per objective and parameter the adjoint, the tangent, the complex step and the finite difference), `max_error`, `passed` |
| `foehncraft.verification-grades` | `docs/verification/grades.json` (D199, generated): per feature `id`, `title`, `grade` (`verified`, `partial`, `unverified`), `why` (the reasons for a lower grade), `gaps`, `range` (validated range: `y_plus_first`, `reynolds`, `prandtl`, `courant`, `skewness`, `mach`) |

## Limitations of a run (D199)

Every result summary (`result.json`, `foehn flow --json`, the Python
`Result.limitations`) carries a list `limitations`, computed at the end of
the run from the case, the report and the grades of the
[verification status](verification/status.md) page compiled into the
binary (`docs/verification/grades.json`). Each entry has `code`,
`feature` (an id of `docs/verification/features.toml`, where one applies)
and `message`:

```json
"limitations": [
  {"code": "LIM001", "feature": "mesh.gmsh", "message": "Gmsh v4 reader is graded partial: ..."},
  {"code": "LIM004", "message": "one mesh only: the discretisation uncertainty is not estimated ..."}
]
```

| Code | Limitation | Taken from |
|---|---|---|
| `LIM001` | a feature in use is graded partial or unverified | the switches of the case against the grades |
| `LIM002` | a feature in use ran outside its validated range | `range` of the feature against the run: mean first-cell y⁺ of the walls, Reynolds number, Prandtl number (energy, passive scalars), largest Courant number, largest face skewness |
| `LIM003` | a steady solve did not settle | a steady solve that stopped at its iteration limit before its tolerance, when no check already failed for it |
| `LIM004` | one mesh only | no level sweep, so no discretisation uncertainty (D67) |
| `LIM005` | a GPU not verified | a GPU not in the verified devices (Tesla T4) |
| `LIM006` | automatic mesh remediation active | the remediation of D50 changed the schemes (MESH002) |
| `LIM007` | the history before t = … s is not physical (thermal acceleration) | `[energy.acceleration]` (D213): the run reports `physical_from` |
| `LIM008` | an operator of a feature in use is not exact on N of M cells | the operator check (D236): `MESH005` with `turbulence.curvature_correction`, `MESH006` with `turbulence.qcr` |
| `LIM009` | the solids carry the cycle-mean state (or its history with `solid = "transient"`), the swing over a cycle only as an estimate | `[energy.cycle]` (D204) |
| `LIM010` | the flow was held during the march (frozen flow) | `[energy.frozen_flow]` (D118): the run reports the frozen steps and refreshes |
| `LIM011` | wall functions on cut cells: the first-cell y⁺ varies with the cut fraction | `[immersed] method = "cut"` with wall functions (D229): smallest, mean and largest y⁺ of every body |
| `LIM012` | subgrid terms at the interface left out | `[les]` with `[vof]` (step 38, LM3, D496): every term of the filtered equations of two fluids that the case leaves out |

Limitations change neither `status` nor the exit code (D199 Q1, Q2): a
run with limitations is `finished` with exit code 0. The human text says
so: the last frame of the log reads "Run finished with N limitations" and
lists them, and `flow.md` starts with a "Limitations" section.

## Diagnostics (D78)

A diagnostic is an object:

```json
{
  "code": "CASE002",
  "severity": "error",
  "key": "mesh.generate.cels",
  "location": [4, 1],
  "message": "unknown key `cels` in [mesh.generate]; did you mean `cells`?",
  "fix": null
}
```

`key` is the case key (`section.key`), `boundary` the boundary of a
boundary-condition finding, `location` line and column in the case file
(for syntax errors and unknown keys), and `fix` a list of `--set`
arguments that resolve it, where one exists (`{"set": ["time.adaptive=false"]}`).
A code keeps its meaning; a retired code stays in the table.

| Code | Severity | Title |
|---|---|---|
| `CASE001` | error | The case file is not valid TOML. |
| `CASE002` | error | A key that the case file does not have (with the nearest key as a hint). |
| `CASE003` | error | A value of the wrong type or an unknown choice. |
| `CASE004` | error | A value outside its range. |
| `CASE005` | error | Settings that do not fit together. |
| `CASE006` | error | A file that cannot be read: the case, the mesh or the restart file. |
| `CASE007` | error | A path outside the read roots or the write roots (D82). |
| `CASE008` | error | A `--set key=value` that cannot be applied. |
| `CASE009` | error | A key that the case needs is missing. |
| `CASE010` | error | A case file that its reader refuses for a reason without a more specific code yet (the message says which); D202. |
| `SCHED001` | error | An entry of `[[schedule]]` that is not valid: its trigger, its order, a key that cannot change during a run, or a value that does not validate (D128). |
| `BC001` | error | A mesh boundary without a boundary condition. |
| `BC002` | error | A boundary condition for a boundary the mesh does not have. |
| `BC003` | error | A condition that a later stage brings. |
| `BC004` | error | A velocity inlet with none or more than one of `velocity`, `normal_velocity` and `profile`. |
| `BC005` | error | `profile = "analytic"` without an `[analytic]` table. |
| `BC006` | error | `profile = "parabolic"` without `max_velocity` or `profile_axes`. |
| `BC007` | warning | `max_velocity` or `profile_axes` without a parabolic profile. |
| `BC008` | warning | A mass-flow inlet with a negative mass flow. |
| `BC009` | warning | Turbulence values in a laminar case. |
| `BC010` | warning | A wall velocity with a component normal to the wall. |
| `BC011` | note | The exact solution leaves the domain through a velocity inlet. |
| `BC012` | warning | A velocity inlet whose velocity points out of the domain. |
| `BC013` | warning | A symmetry boundary that is not planar. |
| `BC014` | error | A net mass flow through the prescribed boundaries and no pressure boundary to balance it. |
| `BC015` | note | No pressure boundary: the pressure level is fixed in the reference cell. |
| `BC016` | error | A flow path whose flow rate is over-specified. |
| `BC017` | warning | Nothing drives a flow: the result is the fluid at rest. |
| `BC018` | note | No prescribed inflow: the flow rate follows from the pressure boundaries. |
| `BC019` | error | A table inlet profile that is missing, unreadable or not a valid table. |
| `BC020` | warning | Faces of a table inlet outside the range of the table (they take the end values). |
| `BC021` | error | A convective outlet in a steady case. |
| `BC022` | error | A convective outlet without `convection_velocity` and no prescribed inflow to take it from. |
| `BC023` | error | Wedge boundaries that do not form one wedge about an axis. |
| `BC024` | warning | A wedge wider than 10° (the axisymmetric error grows with the angle). |
| `BC025` | error | A potential-flow start with a convective outlet and no pressure boundary. |
| `BC026` | error | Walls that add or remove mass in a closed volume (no pressure boundary, no uniform thermodynamic pressure). |
| `BC027` | warning | A wall roughness k_s larger than the first-cell distance on more than 10 % of the wall's area. |
| `BC028` | warning | A turbulence value that the run does not use (on a boundary other than an inlet or a pressure outlet, whose backflow takes the values; `zeta` with a model other than k-ε-ζ-f, ζ-f₀ or the elliptic-blending k-ε); `omega` with an ε model and `epsilon` with SST are converted (ε = C_μ k ω); BC009 stays for laminar cases. |
| `BC029` | error | Two incompatible turbulence specifications on one inlet (for example `turbulence_length_scale` and `viscosity_ratio`, `k` with intensity, or `omega` with `epsilon`). |
| `BC030` | error | A periodic boundary without a periodic partner that names it back, a pair whose faces do not match, or a driving given twice. |
| `BC031` | warning | A periodic pair with no driving (`mass_flow`, `pressure_gradient`) and no body force, in a case without an inlet or an outlet: the flow decays to rest. |
| `SCAL001` | error | A `[boundary.<name>.scalar.<scalar>]` table for an unknown scalar or boundary, without exactly one of `value` and `flux`, or with a condition its boundary does not take (a flux at an inlet, a flux at an outlet or a value at one other than a static-pressure outlet, `periodic` away from a periodic pair, the heat-flux mode with fixed values). |
| `TURB001` | warning | First-cell y⁺ outside the claimed range of the wall treatment on more than 10 % of a wall's area: above 2 with `low-re`, above 300 (above the log layer) with `automatic`, below 30 with `scalable`, outside 30 to 300 with `standard` and `compound` of the k-ε family (per boundary with the area-weighted min, mean and max). |
| `TURB002` | warning | A positivity floor of k, ω or ε acted on more than 0.1 % of the cells in an iteration of the final tenth of the solves (equation and cell count); the run record counts all iterations (`turbulence_floors`). |
| `TURB003` | warning | Inlet turbulence outside the usual range: I > 0.5, or a viscosity ratio below 10⁻² or above 10⁵. |
| `TURB004` | note | Kato–Launder production in a rotating zone: Ω is the absolute-frame vorticity. |
| `TURB005` | note | No wall boundary: the wall distance is infinite (F₁ = 0, F₂ = 0; the ζ-f and EB near-wall terms vanish). |
| `TURB006` | error | A convection scheme or time scheme that is not bounded for a turbulence variable (central in a steady run, Crank–Nicolson). |
| `TURB007` | warning | Model constants changed in `[turbulence.constants]`. |
| `TURB008` | warning | The ν_t cap `max_viscosity_ratio` still acts at the end of the run (cell count). |
| `TURB009` | note | Inlet turbulence defaulted to I = 0.05, r = 10 (boundary named). |
| `TURB010` | note | The curvature correction of SST together with Kato–Launder production: both act on stagnation and swirl regions (the paper uses the standard production). |
| `EXPR001` | error | An expression that cannot be parsed. |
| `EXPR002` | error | An unknown or reserved name in an expression, a constant or a table (with the nearest name as a hint). |
| `EXPR003` | error | An expression that uses a variable its key does not take (`t` in a steady case or in a property, x, y, z in a value for a whole boundary). |
| `EXPR004` | error | A `[tables]` entry that is missing, unreadable or not a valid table. |
| `EXPR005` | error | An expression or constant whose value is not finite where it is evaluated. |
| `MAT001` | error | A material that neither the case nor the database defines (with the nearest name as a hint). |
| `MAT002` | error | A property form that this version does not evaluate, or a property that the flow cannot take yet (a density that varies). |
| `MAT003` | warning | A property evaluated outside the validity range of its data (clamped to the range). |
| `MAT004` | error | Materials whose `base` refer to each other in a cycle. |
| `MAT005` | error | A property value that is not positive and finite. |
| `MAT006` | error | A solid material without density, specific heat or thermal conductivity. |
| `MAT007` | error | A fluid without specific heat or thermal conductivity in a run with the energy equation. |
| `MAT008` | error | An orthotropic thermal conductivity without both axes, or with parallel axes. |
| `MAT009` | error | A user material database file (`[materials] include`, `FOEHN_MATERIALS`) or a property data file (NASA-7 record, table file) that cannot be read or has the wrong format. |
| `MAT010` | error | A water or steam state (`materials.steam`, `foehn steam`) outside IAPWS-IF97, or asked with a set of inputs other than (p, T), (p, h), (p, s), (p, x), (T, x), p or T alone. |
| `SPR001` | error | A `[spray]` value that is out of range, an injector outside the mesh, a spray file (`[spray] include`) that cannot be read or defines `injector` or `liquid` twice, or a `[spray.boundary.<name>]` for a boundary the mesh does not have. |
| `SPR002` | error | The steady spray mode (D260): `[spray.steady]` in a case with `[time]`, or an injector with `start` or `end` in a steady case (its mass flow must not change in time). |
| `SPR003` | error | A `[spray]` in a case with MRF zones, sliding interfaces or a periodic boundary, or two-way coupling with a setting it does not work with yet (solid regions, the frozen-flow march, an algorithm other than PISO), or the steady spray mode with solid regions or, two-way, with the coupled algorithm (not in this version). |
| `SPR004` | warning | Parcels lost: the walk through the mesh failed or a parcel needed more than `[spray] max_substeps` sub-steps in a time step (counted in `spray.csv`). |
| `SPR005` | error | The mass book of the sprays does not close: released liquid differs from the liquid in the flow, stuck, left and lost by more than round-off. |
| `SPR006` | warning | Two-way spray coupling (SP2, D252): the parcel passes of a time step ended at `[spray.coupling] max_passes` with the coupling lag above `tolerance` (fix: more passes or a smaller time step; `spray.csv` counts such steps). |
| `SPR007` | warning | Steady spray mode (D260): streams still in the flow after `[spray.steady] max_time` (caught in a recirculation, or a domain the droplets need longer to cross); their mass flow is counted as unfinished in `spray.csv` and `result.json` (fix: a larger `max_time`). |
| `SPR008` | warning | Steady spray mode (D260 (4)): the source residual of the final stream pass is above `[spray.steady] tolerance`, so the run is not reported as converged (fix: more outer iterations, or a smaller `[spray.steady] relaxation` if the residual swings). |
| `SPR009` | warning | The saturation limiter of D253 held vapour back: the evaporation of a spray cell was above what brings the gas the cell holds and the gas that flows in to adiabatic saturation (transient: in a step; steady: in the final stream pass). Counted in `spray.csv` (`limiter_cells`, `limiter_kg_s`) and `result.json` (fix: more passes or a smaller time step; steady, more outer iterations or a smaller `[spray.steady] relaxation`). |
| `SPR010` | warning | An injector names a device hole (D342) and gives its own `position` and `direction` as well, and they lie more than 5 % of the exit radius plus 10 µm from the hole exit (plus `offset`) or more than 0.5° from the hole axis. The injector's own values are used; check the device's `mount`, `axis`, `reference` and holes, or leave `position` and `direction` out. |
| `IMM001` | error | A triangle surface (STL) with no triangles or with corners whose coordinates are not finite. |
| `IMM002` | warning | An open triangle surface: edges with only one triangle (holes, open borders). Inside and outside still come from the generalised winding number, which closes small holes smoothly; nothing is repaired. |
| `IMM003` | warning | A triangle surface with edges shared by more than two triangles (non-manifold: touching bodies, duplicate or internal triangles). |
| `IMM004` | warning | A triangle surface whose orientation is not consistent: edges whose two triangles run them in the same direction (some triangles flipped). |
| `IMM005` | warning | A self-intersecting triangle surface: pairs of triangles that cross or touch away from their shared corners and edges (exact orientation predicates, D225). The winding number still decides inside and outside. |
| `IMM006` | warning | Degenerate triangles: corners that are repeated or exactly collinear (zero area). |
| `IMM007` | warning | Duplicate triangles: two triangles with the same three corners. |
| `IMM008` | warning | Closed pieces of a surface wound the wrong way: normals that point inward (as given, the body is its complement), or a cavity wound like the outside, which counts as solid (fix: `mesh.heal`, or flip the triangles in the CAD export). |
| `IMM009` | note | A surface hint: a bounding box larger than 20 m (a file in millimetres that was read in metres?) or smaller than 2 mm (a file in metres that was read in millimetres, the default? then `scale = 1`), or distinct corners closer than 1e-9 of the box diagonal (welding candidates, not welded). |
| `IMM010` | note | What was read for a surface body: the kind of file (STL, surface file of MurmelCraft, STEP), its triangles, the unit it was taken in, the size of its box in metres and what was left out of a STEP file. |
| `IMM101` | error | An `[immersed]` value that does not fit: a permeability that is not > 0, a body without the keys of its shape (`centre` and `radius`, `lower` and `upper`), a radius or length that is not > 0, a zero cylinder axis, two bodies with the same name, a `field` body without `fraction`, an `stl` body without `file` or with a `scale` that is not > 0, `file` or `scale` on a body of another shape, no body at all, or an `[immersed.topology]` value out of range (an empty design region, a fluid fraction not in (0, 1], a negative filter radius). |
| `IMM102` | error | An `[immersed]` body in a case it does not fit (L13 stage 1, D226): a turbulence model (penalised walls are laminar and low-Re only; a wall function on a penalised wall is refused), the energy equation (no penalised conjugate heat transfer, Q9), passive scalars, gravity, regions or several fluids, rotating zones, or sprays; a topology search in a transient run. |
| `IMM103` | warning | An immersed body that the mesh does not resolve: no cell lies more than half inside it, or its solid volume on the mesh differs from its exact volume inside the mesh by more than 5 %. |
| `IMM104` | note | The immersed bodies of the case: their solid volume on the mesh against the exact volume, the cells they touch and the sink coefficient μ/K; the design cells of a topology search. |
| `IMM201` | error | The cut of `[immersed] method = "cut"` failed: the bodies fill the whole mesh, a body has the name of a mesh boundary, the mesh is a rank's part or periodic before the cut, or an `[immersed.cut]` value is out of range (`min_volume_fraction` not in [0, 0.9]). |
| `IMM202` | error | Cut cells (L13 stage 2) with a setting they do not have yet: a cut body kept as a solid region without the energy equation, a topology search (it needs the penalised density field), rotating zones or a moving mesh (rigid motion is stage 5). |
| `IMM203` | note | The cut of the immersed bodies: cells cut, removed, split into pieces and merged, the smallest kept volume fraction, the wall area of every body against its exact area where simple (an STL body: the area of its triangles, when the surface is clean and lies inside the mesh), the closure of the cut cells, the cells cut with fewer wall and face points so that the discretisation takes their faces (the fallback), and the merged cells that share several faces with a neighbour (faces not in one plane are kept apart). |
| `IMM204` | warning | Cut cells the merge could not fix: a small cut cell without a neighbour to merge into, or faces whose normal does not point from the cell centroid to its neighbour (the run refuses them). Fix: refine the mesh near the body, or move the body by a small fraction of a cell. |
| `IMM205` | error | A cut body kept as a solid region (L13 stage 2d, D229) is thinner than about two cells: its deepest solid cell lies less than one cell width inside the surface, or small solid cells found no solid neighbour to merge into. Thin solids are not resolved on cut cells (owner decision Q4). Fix: refine the mesh in the body, or model the wall as a thin wall on a region interface (`[interfaces.<name>] thin_wall`, D189). |
| `IMM206` | note | The near-body refinement of `[immersed.refine]` (L13 stage 2f): cells before and after, cells per level, input cells refined by the distance to the surfaces and by the 2:1 balance, cells kept whole (not hexahedra), faces between cells of different levels and faces with hanging nodes, and the largest non-orthogonality, skewness and closure of the refined mesh. |
| `IMM207` | error | The boundary-fitted layers of `[immersed] method = "layered"` (L13 stage 3) cannot be built: no body surface crosses the mesh, a `field` body (a level is not a distance), or faces or cells the discretisation refuses are left after the last round. Fix: refine the background mesh near the bodies (`[immersed.refine]`), give a thinner stack, or use `method = "cut"`. |
| `IMM208` | note | The boundary-fitted layers around the immersed bodies (L13 stage 3): number, first height, growth and thickness of the layers, the height of the outermost against the width of the background cells, columns and layer cells, the height of the first cell measured on the mesh, the share of the wall with layers and with the full stack, columns that end on a sharp edge, the closure, the rounds, the wall area of every body against its exact area where simple, and for a body kept as a solid region (`[regions]`) its cells and the layers inside its wall. |
| `IMM209` | warning | Boundary-fitted layers that do not do their work: a stack much thinner than the background cells (the cut cells still lie close to the wall), a part of the wall without layers since there is no room, or, with `[immersed.layers] y_plus`, a finished run whose y⁺ lies more than a factor 1.4 from the value asked for. Fix: more layers, or a finer background near the bodies (`[immersed.refine]`); for y⁺ the `first_height` the message names. |
| `DAT001` | error | A `[[datum]]` table that cannot be used: a name used twice or with other characters than letters, digits, `_` and `-`, an unknown type, a missing or invalid key of its type (plane point and normal, bound, boundary, zones, STL file, box corners, cylinder, zone), or bad histogram bins. |
| `DAT002` | error | A `[[datum]]` that meets no face or cell of the mesh (a plane outside the domain, an interface between zones that do not touch, an empty volume). |
| `ENE006` | error | An energy setting this version does not have: a passive scalar named `temperature` beside `[energy]`, solid regions with a sliding mesh, a restart with `[energy.acceleration]`, passive scalars or a periodic mesh, or with the variable density (stage 7c) passive scalars in a case with solid regions or the all-speed form (one fluid region runs them since step 35, BFB-1a), the restart of a steady run, a restart file without the state of the density, a periodic pair with a driving or in the heat-flux mode (a pair without them, such as the sides of a channel, runs; the all-speed form runs with no periodic pair), a convective outlet, a wall mass flux or a rotating zone. |
| `ENE008` | error | An `[[energy.sources]]` entry for a region the case does not have, or without exactly one of `power` and `power_density`. |
| `SRC001` | error | A `[[sources]]` table whose cells cannot be found: a name used twice or with other characters than letters, digits, spaces, `_` and `-`, a `zone` the mesh does not have, a `box` with lower > upper, or a `profile` that is negative or not finite. |
| `SRC002` | error | A `[[sources]]` table with nothing to put in, or a part that cannot be used: a `mass` of zero; `temperature`, `composition`, `velocity` or `scalars` without `mass` or with a negative one (mass that leaves takes the state of its cell); mass put in without the `temperature` of its enthalpy (with `[energy]`) or without its `composition` (with `[species]`); `power` or `conductance` without the energy equation; `conductance` without `ambient`; a negative `drag`; a scalar the case does not have. |
| `SRC003` | error | `[[sources]]` with a setting this version does not have: regions (conjugate heat transfer, several fluids, porous regions), several ranks, the volume-of-fluid or two-fluid model, the all-speed form, the coupled solver or mesh motion. |
| `SRC004` | error | A `[[sources]]` table that meets no cell of the mesh: its zone, box and profile together leave no cell with a positive weight. |
| `ENE009` | error | Variable-density settings that do not fit together: a density that does not depend on T, `density = "variable"` with the Boussinesq model, a closed volume with an inlet or outlet, a closed volume of a liquid, or `closed-volume` without the variable density. |
| `CHT004` | error | An `[interfaces.<name>]` table that is not on a region interface (regions unknown, the same, two fluids, or not touching), or without exactly one of `contact_resistance` (≥ 0), `thin_wall` (thickness > 0 with `conductivity` or `material`), `casting_gap` (coefficients > 0, between a material that melts and one that does not) and `phase_change` (the liquid region first, the vapour region second; steady, laminar, with a solid region). |
| `CHT005` | warning | The wick of a `phase_change` interface has to hold a capillary pressure p_v − p_l above its limit 2σ/r (`pore_radius`): it dries out at this load. With the dry-out model (stage HP7, on by default with `pore_radius`) the wick drains above 2σ/r and its dry part stops evaporating, so the heated wall runs hotter; with `dry_out = false` the result assumes a wet wick and is not physical there. Lower the load, shorten the pipe, raise the permeability or take finer pores. |
| `CHT006` | warning | The heat load of a heat pipe (`phase_change` interface) is above one of its heat transport limits other than the capillary one (CHT005): the sonic limit (the vapour chokes at the end of the evaporator), the entrainment limit (the vapour tears liquid from the wick surface), the viscous limit (the vapour pressure drop reaches the vapour pressure) or the boiling limit (bubbles form in the wick at the heated wall). The result, which assumes none of these, is not physical there. Lower the load, raise the operating temperature (a warmer condenser), or change the wick. |
| `EXC001` | error | An `[[output.exchangers]]` table (D194) that cannot be evaluated: `hot` or `cold` is not a fluid region of the case, both are one region or belong to one connected stream, the stream has no inlet or outlet, a name is used twice, or the case is not conjugate (no energy equation, or neither a solid region nor a thin wall between the fluids). |
| `EXC002` | warning | The hot stream of a steady heat exchanger (`[[output.exchangers]]`) gives more or less heat than the cold one takes, by more than 2 % of the duty. Either heat goes elsewhere (an outer wall that is not adiabatic, a source, another stream), and duty, effectiveness and UA are means of the two streams; or the temperatures have not converged: tighten `[solver] tolerance` and solve the energy equation without under-relaxation (`[solver.energy] relaxation = 1.0`), which thin or well conducting walls need. |
| `ACC001` | error | An `[energy.acceleration]` setting that cannot be used: a steady case, no solid region, a region that is not a solid, `inertia_scale` outside (0, 1] and not `"auto"`, `restore` neither `"settled"` nor a time ≥ 0, or a `period`, `window_steps`, `settle_tolerance` or `target_windows` out of range. |
| `ACC002` | warning | The run ended before the true heat capacity of the accelerated solids was restored: the final state is that of the accelerated solids and the history is not physical. |
| `ACC003` | note | The accelerated solids' skin depth of the period, √(2k/(f ρ c_p ω)), is larger than the thickness V/A of a region (V its volume, A its interface area): while accelerated the swing of the period reaches through the wall; it goes away with the restore. |
| `ACC004` | note | A step of the thermal acceleration: the conductances and factors measured, the solids settled, the restore started or finished. |
| `CYC001` | error | An `[energy.cycle]` setting that cannot be used: a steady case, no solid region, together with `[energy.acceleration]`, an adaptive time step, a `period` that is not a whole number (≥ 2) of time steps, or a count, tolerance or relaxation out of range. |
| `CYC002` | warning | A fluid phase of the cycle-averaged loop ended at `max_cycles` while the mean interface heat flow still changed between the last two cycles by more than `cycle_tolerance`: the averages are not those of a periodic flow. |
| `CYC003` | warning | `skin = "effusivity"` with a skin depth of the period √(2k/(ρ c_p ω)) that is not small against the thickness V/A of a solid region (larger than a third of it): the swing reaches through the wall there and the semi-infinite solution does not hold; `resolved_cycles` gives the exact swing. |
| `CYC004` | warning | The cycle-averaged loop stopped at `max_updates` before the wall temperatures and the interface heat flows settled within `tolerance` and `heat_tolerance`. |
| `CYC005` | note | A step of the cycle-averaged loop: a fluid phase averaged, a solid phase solved, the wall temperatures updated, the loop converged. |
| `FRZ001` | error | An `[energy.frozen_flow]` setting that cannot be used: a steady case, no solid region, together with `[energy.acceleration]` or `[energy.cycle]`, the variable density, an adaptive time step, a `time_step` below the `[time]` step, or a `start`, window, tolerance or count out of range. |
| `FRZ002` | warning | The flow of a frozen-flow run did not settle by the window test (an unsteady flow, or a tolerance too tight): the run stayed fully coupled with the `[time]` step from the last freeze or refresh on. |
| `FRZ003` | note | A step of the frozen-flow march: the flow settled and was held, or it was refreshed by coupled steps because the temperatures it depends on had moved. |
| `FRZ004` | warning | A frozen-flow run whose flow boundary values or body force depend on time: the held flow does not follow them between refreshes (`refresh_every`). |
| `ENE004` | warning | A Mach number above 0.3 in a run with the variable density: the low-Mach form loses its validity (the density does not follow the dynamic pressure). |
| `ENE007` | warning | A steady run that converged while its heat balance does not close (imbalance above 1 % of the largest heat flow): the temperature residual is small but the energy solve is not converged; tighten `[solver.energy] tolerance` and raise `max_iter`. |
| `THM001` | error | A steady run whose boundaries leave the temperature level undetermined: no inlet and no `temperature` or convection boundary, and no net heat input. |
| `THM002` | error | A steady run with a net heat input (heat flux, heat flow, source or viscous heating) and no way for the heat to leave: no inlet and no `temperature` or convection boundary. |
| `THM003` | error | A thermal condition on a boundary that cannot carry it: a flux or convection at an inlet or an outlet (an outlet takes only the `temperature` of its backflow), a periodic boundary (other than `periodic` and `bulk_temperature`), a symmetry plane or a wedge. |
| `THM004` | error | A thermal value out of range: a temperature or ambient temperature ≤ 0 K, a heat-transfer coefficient ≤ 0, a heat flow that is not finite. |
| `THM005` | warning | Walls without a `[boundary.<name>.energy]` table in a run with the energy equation: they are adiabatic (listed once). |
| `THM009` | error | A `[boundary.<name>.energy]` table without `[energy]`: the energy equation is solved only with an `[energy]` table. |
| `THM010` | error | A `[boundary.<name>.energy]` table for an unknown boundary, without exactly one condition (`temperature`, `heat_flux`, `heat_flow`, or `heat_transfer_coefficient` with `ambient_temperature`), or with `heat_transfer_coefficient` and `ambient_temperature` apart; a periodic heat-flux pair (`periodic = "heat-flux"` with `bulk_temperature`) given wrongly or on a fluid with a fixed-temperature or convection wall. |
| `THM011` | error | An inlet without `[boundary.<name>.energy] temperature` in a run with the energy equation. |
| `RAD001` | error | A `[radiation]` setting that cannot be used: a case without the energy equation, a case with a moving or sliding mesh or a second phase, a region that is not a fluid region, a count out of range, a wall or a material a radiating gas sees without an emissivity in (0, 1], an `absorption_coefficient` below 0, or a periodic pair that joins a radiating cell to one that does not radiate. |
| `RAD010` | error | A line-by-line case (`radiation.lbl`, `[lbl]`) that cannot run: a line list or partition-sum table that cannot be read or has a broken record (file and line named), an unknown molecule, a state without its partition sums, a grid or line shape out of range, a slab or box that names a state that does not exist, or an exact slab with grey walls (the exact solution needs black walls). |
| `RAD011` | error | A prescribed-field enclosure (`radiation.enclosure`, `[enclosure]`) that cannot run: a size, cell count or pressure out of range, a gas temperature of 0 K or less or mole fractions outside 0 to 1 in a cell, a wall or probe on a side the box does not have, a gas model without exactly one of `wsgg`, `table` and `grey`, a WSGG set of one gas for a mixture, or a look-up table that cannot be read, is for another pressure or lacks a species of the gas. |
| `BUO001` | error | `[gravity]` with a vector of zero length, or a buoyancy model without `[gravity]`. |
| `BUO002` | warning | The Boussinesq model outside its range: β ΔT above 0.1 over the temperatures of the case (the density changes by more than 10 %). |
| `BUO003` | error | The Boussinesq model without what it needs: no energy equation, no expansion coefficient (the fluid's density does not depend on T and `[buoyancy] expansion_coefficient` is not given), `expansion = "curve"` with a constant density, another model or a coefficient beside it, or a reference value out of range. |
| `BUO004` | warning | `[gravity]` with the energy equation but no buoyancy model (the temperature drives no flow); as information: a turbulence model with buoyancy, whose production of k by buoyancy comes in stage 7e1. |
| `BUO005` | error | A variable density in a closed domain, or in a closed fluid part of a case of several fluids (no inlet, no outlet), without `[energy] thermodynamic_pressure = "closed-volume"`: the mass in it would not be conserved. |
| `BUO006` | warning | A pressure boundary with `pressure_kind = "static"` over a height span whose hydrostatic difference ρ_ref g Δz is above the dynamic pressure: a uniform static value drives a flow through the opening. |
| `CMP001` | error | `[energy] density = "compressible"` (the all-speed form, step 33) with a setting it does not take yet, or one that belongs to the low-Mach form (`thermodynamic_pressure`, `pressure_work`); the message names the setting and the stage that brings it. |
| `CMP002` | error | `[energy] density = "compressible"` with a fluid whose density does not depend on the pressure (a constant density, a liquid): the all-speed form needs an equation of state ρ(p, T). |
| `CMP003` | error | The absolute pressure, the density or the temperature of a cell is not positive in a run with the all-speed form: the state left the range of the equation of state (the message names the cell and the value); reduce the time step or the relaxation. |
| `CMP004` | note | The limiter of the upwind-biased face density of the all-speed form acted on the stated share of the faces above Mach 0.9: the density of those faces is first order (at shocks, as intended; a large share in smooth flow asks for a finer mesh or `[compressible] limiter = "none"`). |
| `CMP005` | error | A total-pressure inlet without `total_temperature` in the all-speed form: the static pressure and temperature of its faces follow from the total pressure, the total temperature and the speed by the isentropic relations. |
| `CMP006` | note | Faces of a pressure outlet have a supersonic outflow in the all-speed form: the given pressure is not imposed there (nothing travels upstream), the pressure of those faces is extrapolated from the cells. |
| `CMP007` | note | A transient run with the all-speed form has a fixed-pressure boundary that is not `non_reflecting`: it reflects every pressure wave that reaches it; a case that needs its waves to leave sets `non_reflecting = true` on that boundary. |
| `CMP008` | note | The shock flux of `[compressible] flux = "hybrid"` acted on the stated share of the interior faces: the fluxes of mass, momentum and total energy carry the dissipative part of a central scheme there and are first order (at shocks, as intended; a large share in a flow without shocks asks for a finer mesh or a larger `blending_threshold`). |
| `CMP009` | error | A real gas of the all-speed form (`form = "peng-robinson"` or `"soave-redlich-kwong"`) has no gas state at the pressure and temperature of a cell, a boundary face or a total state: no root of the cubic equation of state there, or its stable root is the liquid one (the gas would condense), or the state left the range of the equation; the message names the place, the state and the critical point. |
| `CMP010` | note | The acoustic Courant number (flow speed plus speed of sound) Δt / Δx of a transient run with the all-speed form is above one: the run is stable, but pressure waves are damped; a case that needs the waves takes a smaller time step. |
| `CMP011` | error | A velocity inlet with `pressure` (the supersonic inflow of the all-speed form: velocity, pressure and temperature given) whose inflow normal to a face is subsonic: a subsonic inflow takes its pressure from the domain, so the given one would contradict it; remove `pressure`, or use a total-pressure or a mass-flow inlet. |
| `CMP012` | note | Faces of a velocity inlet without `pressure` have a supersonic inflow in the all-speed form: the pressure of those faces is extrapolated from the cells, so nothing fixes the pressure of the gas that enters; a supersonic inflow gives `pressure` on the velocity inlet. |
| `CMP013` | warning | The positivity of a steady run with the all-speed form (`[solver.limits]`) acted: the stated cells had their fall of the absolute pressure or the temperature in one outer iteration cut to `positivity_rate`, or a value set to `pressure_min`, `temperature_min` or `temperature_max`, and their pseudo-time step was cut. A converged run has no such cell in its last outer iteration: one that still limits there is not converged; the message names the cell with the largest fall. |
| `CMP014` | note | The pressure of a `compressible-liquid` in the all-speed form is negative at the end of the run: a real liquid would boil there (cavitation, column separation); the all-speed form has one phase, so the result holds only while the liquid stands the tension. |
| `MON001` | error | A `[[monitor]]` name that cannot be a column: empty, not lower-case letters, digits and `_` starting with a letter, a name of the expressions, or used twice. |
| `MON002` | error | A `[[monitor]]` with an unknown `quantity`, or with both `quantity` and `expression`. |
| `MON003` | error | A `[[monitor]]` on a boundary, zone, region or phase the case or the mesh does not have, or on a zone without cells of the flow mesh. |
| `MON004` | error | A `[[monitor]]` without a key its quantity needs: `boundaries`, `field`, a non-zero `axis` (torque, power), `of` naming a force or torque monitor, `direction` or `length` (coefficient), `area`; or with one that does not fit: `zone` together with `region`, `phase` on a quantity that is not taken over a volume. |
| `MON005` | error | A `[[monitor]]` field the run does not have (pressure, velocity_x/y/z, speed, temperature with `[energy]`, or a scalar of the case). |
| `MON006` | error | A `[[monitor]]` expression that uses a name that is no monitor and no constant, or monitors whose expressions refer to each other in a cycle. |
| `MON007` | error | A `[[monitor]]` quantity the physics of the case cannot give: heat flow or heat flux without the energy equation or over a boundary that is not a wall, power without `omega` or a turning zone, a coefficient without the reference velocity. |
| `REG001` | error | A region that is not a fluid where it cannot be: a solid region without `[energy]` (solids are solved by the energy equation, stage 7d1), or a solid material as the `[fluid]`. |
| `REG002` | error | A region that names a cell zone the mesh does not have, a region whose zones hold no cell, or a zone in two regions. |
| `REG003` | error | In a case of several fluid parts (fluid cells connected without a solid between them), a part with an inlet or an outlet but without a pressure boundary: its mass flow has no way to balance. Give it a pressure outlet or inlet, or close it through a periodic pair. A part without any inlet or outlet is closed and gets a reference cell of its own. |
| `REG004` | error | Two fluids of different materials (or temperatures) share a face: that is a two-phase interface (multiphase, L3); put a solid region or a thin wall between them, or give both regions the same fluid. |
| `REG005` | note | The fluid parts of the case: their number, regions and fluids. |
| `REG006` | error | A setting that does not yet work with several fluids in one case (D194): a closed volume of a variable density or the Boussinesq model in a heat pipe, `pressure_kind = "static"` with gravity, a rotating zone or frame, passive scalars or a convective outlet. |
| `REG007` | error | A key of `[regions.<name>.initial]` that does not fit: a solid region takes `temperature` only, turbulence start values come as `k` with one of `omega` or `epsilon`, and a start temperature needs `[energy]`. |
| `REG008` | error | A start temperature, k, omega or epsilon of `[regions.<name>.initial]` that is not > 0. |
| `POR001` | error | A porous region without its matrix (`[regions.<name>.porous]` with `viscous`/`inertial` or `honeycomb`), contradicting or invalid values, direction-dependent values without `axes`, a matrix in a region that is not porous, or with `[energy]` a matrix without `solid`, porosity, h or a. |
| `POR002` | error | A setting that does not yet work with porous regions (porous plan, D279): with the energy equation a cycle-averaged or accelerated energy mode or a density that varies, passive scalars, a turbulence model, a rotating zone, or direction-dependent resistances whose axes are turned against the mesh axes. |
| `POR003` | error | A moist porous matrix (`[regions.<name>.porous.moisture]`) without its isotherm, with invalid values, without the energy equation and the matrix material, without the vapour as a transported species, with two different vapours, or together with a spray. |
| `POR004` | warning | A porous Nusselt table (`[regions.<name>.porous] table`) met channel Reynolds numbers or gas temperatures outside its range: those cells took the value at the end of the range (no extrapolation, D273); extend the table. |
| `SPE001` | error | Invalid `[species]` settings or compositions: an unknown species (the GRI-Mech 3.0 set), a species named twice, a closure species not in `names`, fractions that do not sum to 1 or leave the closure species negative, both or neither of `mole_fractions` and `mass_fractions`, an inlet without `[boundary.<name>.species]`, `properties = "mixture"` or `diffusion = "lewis"` without `[energy]`, or a variable density without an ideal-gas fluid with its molar mass. |
| `SPE002` | error | A setting that does not yet work with species (stage SF1): regions (solids, several fluids, porous regions); conjugate walls come with SF5. |
| `SPE003` | warning | The transported mass fractions summed to more than 1 somewhere by more than 1e-4, so the closure species was held at zero there: the solve is not converged, the tolerance of `[solver.scalar]` is too loose, or the limiter lets extrema pass (`limiter_epsilon`). |
| `FOG001` | error | Invalid `[fog]` settings: no `[energy]`, `[species]` without `properties = "mixture"`, the vapour or its liquid species (`H2O`, `H2O(L)`) not in `[species] names` or the liquid as the closure species, a vapour whose liquid is unknown (give `[fog.liquid_properties]` with `liquid_density`) or whose given numbers make no sense, soluble nuclei or the built-in Mie table with a vapour other than water, `nodes` outside 1 to 3, a factor or a liquid density that is not > 0, a steady case, `[solver] outer_iterations` below 2, `[chemistry]` with a flamelet table or a flame speed or together with `[fog.turbulence]`, or a `handover_radius` (C3) that is not > 0 or above 1 mm, or without its parcels: a `[spray]` of water evaporating into the fog's vapour (`[spray.liquid] vapour = "H2O"`, evaporation on), `[spray.coupling] mode = "two-way"`, no `[spray.steady]`, and `[energy] mixture_enthalpy` on. |
| `FOG002` | warning | The fog step of a cell (nucleation and growth over the time step) used all of `[fog] max_sub_steps` before the end of the step; the rest of the step had no fog sources in those cells. Counted in `fog.csv` (`capped_cells`); fix: a smaller time step or more sub-steps. |
| `FOG003` | warning | `[fog.drift]`: droplets would have fallen or deposited out of their cell within one time step; at most nine tenths of the content of a cell leaves it per step (a quarter with `scheme = "bdf2"`), so there the fog settles or deposits too slowly. Counted in `fog.csv` (`limited_cells`), without the cells below 1e-4 of the densest fog; fix: a smaller time step (fall speed × time step below the cell height) or taller cells at the walls. |
| `CHM001` | error | An invalid chemistry mechanism or reactor input: an unknown built-in mechanism, a mechanism file that does not parse, a reaction that does not conserve the elements, a species without thermodynamic data, an unsupported rate form (pressure-dependent Arrhenius, Chebyshev, SRI fall-off, a specific collider) or unit, or a reactor input with an invalid composition, temperature, pressure or time. |
| `CHM002` | warning | The stiff chemistry integrator of a reactor did not reach the end of its interval within `max_steps`, or its step became too small: raise `max_steps`, loosen `rtol`, or check the mechanism and the state. With balanced splitting (`[chemistry] splitting = "balanced"`): more than 1e-4 of the cell steps took the reactor alone, because the reactor forced by the transport did not reach the end of the step or ended with a mass fraction below zero (a front that passes a cell in fewer than about three time steps): use a smaller time step. Up to 1e-4 of the cell steps the count is a note of the log and `chemistry.reactor_fallbacks` of the report; the first ten steps of a run or restart, its start-up, are not counted. |
| `CHM003` | error | A setting that does not work with chemistry in the flow: a steady laminar case, a turbulence model without a turbulence–chemistry interaction (`interaction = "edc"` or `"edm"`, SF3), an interaction without a turbulence model, sprays, or ranks. |
| `CHM004` | warning | The fine-structure reactor of the eddy dissipation concept (SF3) failed in some cells (too many steps, the step became too small, or a state out of range); those cells kept the rates of their last renewal (steady) or got no reaction source in that step (transient): raise `[chemistry.integrator] max_steps`, loosen `rtol`, or check the state of the cells. |
| `FUE001` | error | An invalid fuel surrogate input (`fuel.surrogate`, step 35 BFB-2a): an ultimate analysis with an unknown element or that does not sum to 100 % with the ash (and the moisture), a fixed carbon above the carbon, a heating value that releases no heat, volatile species outside the mechanism or not made of C, H and O, the wrong number of ratios, a split that needs a negative amount of a species (the message gives the range of the ratio that holds), or a bed stream whose char needs more oxygen than the fluidising gas brings. |
| `FUE002` | error | An invalid solid fuel particle input (`fuel.particle`, step 35 BFB-5): a diameter, density, temperature, specific heat or rate that is not positive, start fractions that do not sum to 1, a particle with volatiles but no `[particle.devolatilisation]` (or more than one of `rate`, `fractions` and `routes`), fraction shares that do not sum to 1, a route that forms char without its own `products` or whose products and char yield do not sum to 1, `kinetic` drying without its `rate`, gasification by H2O with a mechanism without H2, more gas species than the kernel holds, or gas mole fractions over species outside the mechanism. |
| `FUE003` | error | An invalid reduced bed (`fuel.bed` or `[bed]` of a flow case, step 35 BFB-6a): a surrogate case without `[bed]`, a `[bed.heat]` value that is negative or not finite, an emissivity outside (0, 1], radiation without the bed `surface_area`; in a flow case a bed boundary that is not a mass-flow inlet with species and energy, whose mass flow or temperature is not that of the bed stream, a case without `[species]` and `[energy]`, a transient case, ranks or regions, or a `surface_area` that is not the area of the boundary. |
| `FUE004` | warning | The reduced bed cannot hold its preset temperature: with no volatiles burnt in it, it still releases more heat than its routes take (too hot), or burning all the volatiles its fluidising gas has oxygen for still leaves it short (oxygen-limited). The share sits on its bound and the report gives the heat surplus or shortfall. |
| `FUE005` | warning | The reduced bed of a flow case (`[bed]`, BFB-6a) is not converged with the flow: the coupling residual, the change of the bed's radiation to the freeboard since its last solve over the heat input of the fuel, is above `[bed] tolerance` at the end. |
| `LES001` | error | An invalid `[les]` section (step 37, LES1): a steady case, a turbulence model (hybrid RANS-LES is `[turbulence.hybrid]`), regions, the two-fluid model (`[two_fluid]`; `[vof]` works), the all-speed form or species (energy and passive scalars work, with a subgrid flux at the turbulent Prandtl number), a model constant that is not a number > 0, or an invalid `[les.wall_model]` (LES5: on several ranks, a boundary that is not a wall, an exchange layer outside 1 to 20, a negative time filter), or an invalid `[les.dynamic]` (the dynamic procedure: `model = "none"`, a filter ratio not > 1, a coefficient clip or θ not > 0, `planes` without one or two homogeneous directions); `[turbulence.hybrid]` (LES3) in a steady case or on several ranks. With `[vof]` (step 38, LM3) also: the dynamic procedure or a wall model, `[les.interface]` without `[vof]`, a coefficient without its model, a `damping_side` that is no phase, a `central_blending` outside [0, 1] or without a central scheme, and a `volume_fraction_flux` together with `[energy]`; `model = "k-equation"` with the dynamic procedure, a wall model, a mesh that moves or a Runge–Kutta scheme. |
| `LES002` | error | An invalid `[[synthetic_inflow]]` (step 37, LES4): a steady case, several ranks, a boundary that is not a velocity inlet or whose set velocity changes in time or does not flow in, a length scale that is not > 0, Reynolds stresses that are not positive semi-definite, or two synthetic inflows on one boundary. |
| `LES003` | error | An invalid Runge–Kutta step `[time] scheme = "rk3"` or `"rk3-imex"` (step 37, LES7): a turbulence model, regions, a multiphase model, a variable density or the all-speed form, sprays or fog, a moving mesh, rotating frames, immersed bodies, convective outlets, an algorithm other than `piso`, or `error_tolerance`. |
| `REG009` | error | `temperature = "inlet"` in `[regions.<name>.initial]` for a region whose fluid part has no inlet with `[boundary.<name>.energy] temperature`. |
| `REG010` | note | The start values of the regions and fluid parts and where they come from: given, a boundary value, a Laplace solve between the pressure boundaries of a part, or the inlets. |
| `REG011` | error | A model of a fluid region (`[regions.<name>] turbulence`, `turbulent_prandtl`, D194) that cannot be used: a turbulence model other than `laminar` or the one of `[turbulence]`, a laminar region that shares faces with a turbulent one, a model on a solid region, start values of the turbulence in a laminar region, a case with LES or (laminar regions) rotating zones, or `[regions.<name>.buoyancy]` with another model than `[buoyancy]` or `none`, without a `[buoyancy]` model of the case, in a heat pipe, or different in two regions that share faces. |
| `PRS001` | error | An absolute pressure value (`[fluid] pressure_values = "absolute"`, the default from case format 0.7, D239) that is zero or negative: a boundary `pressure` or `total_pressure`, `[initial] pressure`, `[pressure] reference_value` or an operating pressure; set `pressure_values = "gauge"` for values relative to the operating pressure. |
| `PRS002` | warning | An absolute pressure below 1 kPa in a gas (density below 50 kg/m³): it looks like a gauge value; set `[fluid] pressure_values = "gauge"` if it is one. |
| `PRS003` | error | A fluid part whose operating pressure cannot be taken from its pressure boundaries (absolute values, D239): their values are expressions only; give `[fluid] operating_pressure` or `[regions.<name>] operating_pressure`. |
| `PRS004` | error | A case-wide absolute `[initial] pressure` in a case whose fluid parts have different operating pressures: leave it out (each part starts at its own operating pressure) or give the start pressure per region. |
| `PRS005` | note | The pressure convention of the case file (absolute or gauge) and the operating pressure of every fluid part with where it comes from (D239). |
| `MRF001` | error | An `[[mrf]]` table and a `[[sliding]]` table that turn the same cells (one of them without a `zone`, or both with the same one): a zone is turned by a moving reference frame (steady or transient, D185) or by a sliding mesh (D182), not by both. |
| `MRF002` | error | An `[[mrf]]` table with no or two angular velocities (`omega`, `rpm`), a zero axis, a cell zone the mesh does not have (with the nearest name as a hint), no `zone` where there are several tables, or a zone that two tables rotate. |
| `MRF003` | warning | The interface or a boundary of a rotating zone is not a surface of revolution about its axis: the relative flux of the cells next to it does not close, and the solution there is not that of a frozen rotor (cell count and worst closure error). |
| `SLD001` | error | A `[[sliding]]` table in a steady case: the sliding mesh moves in time (D182); a steady case with a rotating zone uses `[[mrf]]` (D55). |
| `SLD002` | error | A `[[sliding]]` table with no or two angular velocities (`omega`, `rpm`), a zero speed or axis, a `shift` of 0 or of a whole turn, a cell zone the mesh does not have (with the nearest name as a hint), or a second table (one rotor per case so far); with the interface imprinted: `rotor_interface` without `stator_interface`, no `zone`, or a `shift` (the time step is free). |
| `SLD003` | error | The time stepping does not fit the sliding mesh: the time step is not `shift` × 2π/(sectors × Ω) (the right value is given), the step is adaptive or error controlled, `end_time` is not a whole number of steps, or `[verification]` asks for a sweep over levels or time steps; with the interface imprinted the scheme must be fully implicit (`extrapolation = false`, at least 2 `outer_iterations`). |
| `SLD004` | error | The rotor cannot be moved by whole sectors: its cells have no image when it is turned by one sector (it is not a ring of identical sectors about the axis), or a boundary of the rotor is not a wall, slip wall, symmetry plane or wedge. |
| `SLD005` | error | The interface of a sliding mesh by imprinting cannot be imprinted: a boundary or cell zone of `[[sliding]]` is missing or wrong, the two interface boundaries are not on one circular cylinder about the axis or do not cover the same surface, rotor and stator cells share a face or a node, a `[boundary]` table names an interface boundary, or `run.restart` names the file of a steady run (a sliding mesh continues from a file of its own run). |
| `SLD006` | warning | The cells next to the imprinted interface of a sliding mesh do not close (|Σ S|/Σ |S| above 1e-8): the faces of the interface are not those of a mesh extruded along the axis, and the mesh flux of the rigid turn leaves a small mass source. |
| `MOV001` | error | A `[mesh_motion]` table that cannot be used: a steady case (the mesh moves in time), a displacement expression that does not compile, both or none of `displacement` and `bundle`, or a case with what the deforming mesh of stage MS0 does not work with yet (turning zones, regions, sprays, immersed bodies, periodic boundaries, the check of `[run] ranks`, an error-controlled time step, a sweep over levels), or a restart file whose nodes the displacement does not put there or whose node, cell or face order is another. |
| `MOV002` | error | The prescribed displacement of `[mesh_motion]` turns a cell inside out (its volume is no longer positive); the message gives the time, the cell and its place; with `[mesh_motion] grid = "block"` the block grid of a body that folds even after the variational smoother. |
| `MOV003` | error | The deforming mesh moves a boundary that is not a wall out of its own plane (a face sweeps a volume): only walls move with the mesh; the nodes of symmetry planes, wedges, inlets and outlets may only slide along them. |
| `MOV004` | error | The deforming mesh changes the volume of a closed domain (no pressure boundary) of constant density: an incompressible fluid cannot be compressed; give it a pressure boundary or the variable density of a closed volume. |
| `MOV005` | error | The motion bundle of `[mesh_motion] bundle` cannot be used: no `motion.json`, another format or format version than this solver reads, a field the reader must not ignore (`knots`), seals or regions that do not fit the epochs and events or stand under a format version before 0.4, a motion law with impossible numbers or one whose values differ from the mesher's check values, a patch in two lists, epochs or events that do not cover the cycle, or no certificate or one that breaks its own limits. |
| `MOV006` | error | A file of the motion bundle is missing, is not the file the bundle was written with (its BLAKE3 digest differs from `motion.json`), or its mesh does not fit the index: another number of cells or points, a boundary in none of the patch lists, a patch of a seal on the mesh of an epoch in which it is open (or none where it is closed), a weight array that is missing or not from 0 to 1, a weight other than exactly 1 on a patch of its body or other than exactly 0 on a fixed patch. |
| `MOV007` | error | The run reaches an event of the motion bundle that it cannot pass: the hand-over to the mesh of the next epoch carries the flow, the energy, scalars, species and the turbulence fields of one fluid; a case with a spray, solid regions, periodic boundaries, field statistics or a sweep over levels, and one of the all-speed form with species, a real gas or the explicit method, ends before the event, and so does a run whose crank angle lies outside the certified range of its epoch. |
| `MOV008` | error | The replay of a motion bundle without flow failed a check: a cell without positive volume, a volume ratio, non-orthogonality or aspect ratio beyond the limits of the certificate, a domain volume that differs from the mesher's expected or certified value, or the space conservation law not closed to round-off; `replay.json` holds every number. |
| `MOV009` | error | The transfer file of an event of the motion bundle cannot be used: it is missing or not HDF5, has another format, format version, epoch pair, angle or cell counts than `motion.json` names, a data set of another length, a cell number outside the meshes, a cell that is both kept and remapped, an overlap volume that is zero (or negative before format 0.3), overlaps that carry gas across a closed seal, or overlaps that do not close: the overlap volumes of a cell do not add up to its volume on the old or on the new mesh within `certificate.limits.closure`. |
| `MOV010` | error | A body that moves the mesh (relief valve stage RV2, `[mesh_motion] body`) cannot be used: no or another `[[bodies]]` entry of that name, more than one body, a hinged body, a body without a wall `boundary` of the case and the mesh, `morphing`, `rigid`, `seal`, `grid`, `smooth_lift` or `slide` without `body`, `grid = "block"` without `[mesh.block]`, with `morphing`, `rigid` or `pin` or on a mesh that is not that block grid, a negative `smooth_lift`, a seal box that holds no interior face, a seal cell without a gradient once the cell across the seal is left out, a body lighter than the fluid it moves (added mass; the explicit coupling would be unstable), several ranks, a part of the mesh that touches neither the body nor a fixed boundary (harmonic morphing), or a restart file with the state of another body. |
| `MOV011` | warning | The fluid a body moves weighs (added mass, estimated before the run) more than a third of the body: the explicit coupling of stage RV2 may oscillate; check the lift for a swing from step to step (more than the body itself is refused, MOV010). |
| `MOV012` | error | An elastic structure in the flow (stage MS6, `[mesh_motion] structure`) cannot be used: no or another `[[structures]]` entry of that name, more than one, no `boundaries` or one that is not a wall of the case and the mesh, a 2D flow and a structure of beams without `width`, a value out of range, a wedge boundary, or what the repeated time step of the coupling does not work with yet (several ranks, a density that follows the temperature or the pressure, `[vof]`, `[two_fluid]`, sprays, fog, chemistry, circuits, a synthetic inflow, the energy cycle, acceleration or frozen flow), or a restart file with the state of another structure. |
| `MOV013` | error | The coupling of the flow and an elastic structure diverges inside a time step (`[structures.coupling]`): the wall of the flow and the structure move away from each other from pass to pass. A smaller `relaxation`, `method = "iqn-ils"` or a shorter time step helps. |
| `MOV014` | warning | A time step in which the coupling of the flow and an elastic structure did not reach its tolerance in `max_iterations` passes (`[structures.coupling]`): the step goes on with the last pass; the result counts these steps. |
| `MOV015` | error | A motion bundle whose valves close (engine stage EN2) that the case cannot run with: a patch of a seal without a `type = "wall"` condition, a region with an inlet but no pressure boundary while the valve is closed, a patch that names a region but touches two, regions that an event names but the epoch meshes do not part or join, several ranks. |
| `MOV016` | error | A valve that opens between regions whose thermodynamic pressures differ by more than `[engine] max_pressure_jump`: the low-Mach form would equalise them within the event, a real opening is a compressible blow-down. |
| `ENG001` | error | A case whose `[engine]` and `[mesh_motion] bundle` do not fit: an `[engine]` table without a bundle (the engine speed turns the cycle parameter of a motion bundle into time), a bundle without an `[engine]` table, a speed that is not a positive number, a key of `[engine]` in crank angle that says something else than `[time]` does or is out of range, or an `[engine.cylinder]` without a cell in it. |
| `ENG002` | warning | `engine.estimate`: the flow the piston drives through the open valves is too fast for the low-Mach form over part of the cycle (mean Mach number in the valve curtain above 0.3): the density and the pressure there miss the effect of the speed. An error at a Mach number of 1, which the flow through a gap cannot exceed: such a case needs the all-speed form. |
| `ENG003` | error | `engine.report` cannot read a run: no `engine.csv` (a run writes it with `[engine.cylinder]`), a table that is broken or was not written by a run, or field files of the same crank angle on different meshes. |
| `VOF001` | error | A `[vof]` value that does not fit: not exactly two `[[vof.phase]]` tables, a density or viscosity that is not > 0, a negative surface tension, `thinc_beta` outside (0, 20], `max_courant` outside (0, 1], more than 10 smoothing passes, a negative `interface_damping`, `full_stress` without a phase that has a `rheology`, an α outside [0, 1] (`initial`, a region, an inflow), a region without the keys of its shape, an inflow for a boundary the case does not have or an expression that gives a value outside [0, 1], a `[[vof.gauge]]` with a name that is no word or appears twice, on a mesh that moves, or without gravity along x, y or z, a `contact_angle` outside [0, 180] degrees, for a boundary that is not a wall of the case or without surface tension, a `scalar_diffusivity` that is negative or for a name that is not in `[scalars]`, a phase without `specific_heat` and `conductivity` > 0 in a case with `[energy]`, or a `[vof.phase_change]` without `[energy]`, with a `liquid` that is no phase, a `pressure` outside the saturation line of IAPWS-IF97, a saturation temperature or latent heat that is not > 0, or a `relaxation` that is not > 0. |
| `VOF002` | error | A `[vof]` case with a setting this version (MP1, MP2) does not have: a steady case, a turbulence model with an elliptic equation or a hybrid RANS-LES model (`[turbulence.hybrid]`), a variable density of `[energy]`, species, a `[buoyancy]` model, regions or several fluids, sprays, penalised immersed bodies (`[immersed] method = "cut"` works), the coupled algorithm, a rotating domain (`flow.frame_rotation`; `[[mrf]]` works), a sliding mesh in conformal stepping (`rotor_interface` and `stator_interface` work), or a periodic pair driven by a mass flow. |
| `VOF003` | warning | The volume of phase 1 clipped to keep 0 ≤ α ≤ 1 is above 10⁻⁶ of the phase volume over the run (fix: a smaller `[vof] max_courant` or converged pressure corrections; `vof.csv` counts it per step). |
| `VOF004` | error | The restart file does not fit the `[vof]` case: a run without `[vof]` or a steady run wrote it, or a run with other phases, or its volume-of-fluid state is incomplete (fix: continue from a file of the same case). |
| `TWF001` | error | A `[two_fluid]` value that does not fit: a dispersed phase (`[two_fluid.gas]` or a `[[two_fluid.phase]]`) with a density, viscosity or bubble diameter that is not > 0, a density not below that of the liquid of `[fluid]`, both `[two_fluid.gas]` and `[[two_fluid.phase]]`, more than 8 phases, a phase name that is empty, repeated or not letters, digits and `_`, a negative surface tension, an α outside [0, 1) (`initial`, an inflow) or fractions of all phases that add up to 1 or more (an `initial` expression may reach 1, a pure layer), `pressure_force = "face"` with the first-order transport, an inflow for a boundary the case does not have, `lift = "constant"` without `lift_coefficient`, `max_courant` outside (0, 1], a negative `turbulent_dispersion`, `bubble_viscosity` or `virtual_mass`, or a `[two_fluid.blending]` with a `liquid_diameter` that is not > 0 or fractions that do not keep 0 ≤ `continuous_start` < `continuous_full` ≤ 1, or a `[two_fluid.turbulence]` (MP5b) without a turbulence model or with a negative `added_mass`, or a `[two_fluid.energy]` (MP5c) with a c_p, conductivity, temperature, `turbulent_prandtl` or `inside_nusselt` that is not > 0, `liquid_density = "ideal-gas"`, an inflow temperature for a boundary the case does not have, a `heat_flux` on a boundary that is not a wall, a dispersed phase without its `[two_fluid.energy.phase.<name>]` or such a table for no phase, `density = "ideal-gas"` without `molar_mass`, or a `phase_change` that names no phase or a phase whose density is not `"if97"`. |
| `TWF002` | error | A `[two_fluid]` case with a setting this version (MP5) does not have: `[two_fluid.boiling]` with more than one dispersed phase, a steady case, a time scheme other than bdf1, an adaptive time step, `[vof]`, `[energy]` (heat comes with `[two_fluid.energy]` or `[two_fluid.boiling]`), `[two_fluid.energy]` together with `[two_fluid.boiling]`, passive scalars or species, a `[buoyancy]` model, regions or several fluids, sprays, immersed bodies, the coupled algorithm, sliding interfaces, a turning domain (`flow.frame_rotation`), a moving mesh, a driven periodic pair (`mass_flow`, `pressure_gradient`), a turned periodic pair with `pressure_force = "face"`, convective outlets, a `[flow] body_force`, ranks, or an own turbulence per dispersed phase (`[two_fluid.turbulence] dispersed = "own"`, MP5b) with a model other than k-epsilon, realizable-k-epsilon or k-omega-sst. |
| `TWF003` | error | A restart file that does not fit a `[two_fluid]` case (MP5a): it holds no state of the two-fluid model (a run without `[two_fluid]` wrote it), it was written with other dispersed phases (names or order), or one of its two-fluid arrays is missing or has another length than the mesh. |
| `CAV001` | error | A `[two_fluid.cavitation]` value that does not fit (step 36, CV1): a `phase` that is no dispersed phase of the case, a vapour phase whose `[two_fluid.energy.phase.<name>]` density is not `"if97"` or `"saturated"` (`"saturated"` for a liquid of the library, CV2b), a `vapour_pressure` that is not > 0 or names a liquid that is neither `"water"` nor in the liquid library, a `nuclei_density`, `nucleus_diameter` or `maximum_diameter` that is not > 0, a `maximum_diameter` below the `nucleus_diameter`, a `condensation_floor` outside [0, 1), a `vapour_max` outside (0, 1) (CV2), or in `[two_fluid.cavitation.erosion]` (CV6) a `driving_pressure` that is not > 0, a `from` below 0, or a `walls` name that is no wall of the case. |
| `CAV002` | error | A `[two_fluid.cavitation]` case with a setting this version (CV1) does not have: no `[two_fluid.energy]` (cavitation needs the temperatures and densities of the phases, D473), a `[two_fluid.energy] phase_change` as well (the vapour of cavitation makes its own phase change), or `[two_fluid.boiling]`. |
| `CAV003` | error | The vapour pressure of `[two_fluid.cavitation]` out of the range of its fit (CV1): a temperature of the liquid at the start or an inflow outside 273.15 K to 647.096 K, where IAPWS-IF97 gives the vapour pressure of water (for a liquid of the library: outside its triple point to its critical temperature, CV2b), or a constant `vapour_pressure` above the critical pressure of water (22.064 MPa). |
| `NOZ001` | error | An `[[output.nozzle]]` table that cannot be used (step 36, CV4): a name that is used twice or has other characters than letters, digits, `_` and `-`, an `inlet`, `outlet` or `exit` that is no inlet or outlet of the case or has no faces in the mesh, the same boundary as `inlet` and `outlet`, a plane without a normal, with a `radius` that is not > 0 or without interior faces of the mesh in it, or a `flow_share` outside (0, 1]. |
| `NOZ002` | error | `[[output.nozzle]]` with a setting this version (CV4) does not have: a sliding or moving mesh, `[regions]`, `[vof]` or a variable density of `[energy]`. |
| `NOZ003` | warning | The values of an `[[output.nozzle]]` that an injector should not take as they are: the run ended before the averaging starts (`from`), so they are those of the last state, or there is no net flow out of the hole. |
| `NUC001` | error | A `[nuclei]` value that does not fit (step 36, CV7): a `concentration`, `nuclei_per_parcel`, `reference_pressure`, `surface_tension`, `vapour_pressure`, `sound_speed`, `event_diameter`, `cavity_diameter`, `tolerance` or one of the `diameters` that is not > 0, `shares` that are not one number >= 0 per diameter, a `polytropic_exponent` below 1, a `from_vapour` that is not below `to_vapour`, no `vapour_pressure` without `[two_fluid.cavitation]`, a `cavity_diameter` with `[nuclei.hybrid]`, or `[nuclei.hybrid]` without `[two_fluid.cavitation]`. |
| `NUC002` | error | `[nuclei]` with a setting this version (CV7) does not have: a steady case, `[[mrf]]` or `[[sliding]]`, a moving mesh, periodic boundaries, `[vof]`, solid regions or `[energy]`. |
| `NUC003` | error | The book of the nuclei does not close: released and returned nuclei differ from those in the domain, left, handed to the vapour phase and lost by more than round-off. |
| `NUC004` | warning | The domain holds more nuclei than `[nuclei] max_parcels` parcels, or some were lost (a failed walk or bubble equation): the run goes on with fewer nuclei than `concentration` asks for; raise `nuclei_per_parcel` or `max_parcels`. |
| `ROT001` | warning | A wall of a rotor does not turn with its zone (a stationary shroud in a rotating zone): its torque is in that of the rotor, but the shaft power −Ω·T is not its work on the fluid; give the walls of the rotor in `walls` of the `[[mrf]]` or `[[sliding]]` table. |
| `ROT002` | error | A `walls` entry of `[[mrf]]` or `[[sliding]]` that is not a wall of the case, or an `[[output.machines]]` table without a turning zone, with a `rotor` that is no turning zone (or none where there are several), without an inlet or an outlet, with a boundary the case does not have, or with a name used twice. |
| `MESH001` | warning | Faces whose skewness exceeds `solver.skewness_limit` (poor cells, typically tetrahedra of a mesh that was not optimised). |
| `MESH002` | note | Cell-quality remediation (D50): the run uses other schemes than set because of poor cells. |
| `MESH007` | error | A `[mesh.refine]` table that cannot be used: no quantity, a share, a number of levels or a distance out of range, a boundary the mesh does not have, a wedge, or a mesh in which no hexahedron could be halved. |
| `MESH003` | error | A mesh file that cannot be read: missing, of an unknown format, truncated or damaged (the reader says where); D202. |
| `MESH004` | warning | The operator check (D236): the least-squares gradient of a linear field is not exact on some cells (a degenerate or badly conditioned stencil); the cells are listed worst first. |
| `MESH005` | warning | The operator check (D236): with `turbulence.curvature_correction`, the velocity Hessian (DS/Dt) is not consistent for a quadratic field on some cells (error above `solver.operator_tolerance`), so the correction does not converge with the mesh there; the cells are listed worst first. |
| `MESH006` | warning | The operator check (D236): with `turbulence.qcr`, the velocity gradient is first order on some cells (error above `solver.operator_tolerance` for a quadratic field), so the divergence of the explicit QCR stress does not converge with the mesh there; the cells are listed worst first. |
| `RUN001` | note | Stopped by the `.stop` control file. |
| `RUN002` | note | Stopped by a signal (SIGTERM, SIGINT or SIGUSR2). |
| `RUN003` | warning | Stopped at the wall-time limit (`[run.limits] max_wall_time`). |
| `RUN004` | warning | Stopped at the step or iteration limit (`[run.limits] max_steps`, `max_iterations`). |
| `RUN005` | warning | Stopped at the output-volume limit (`[run.limits] max_output`). |
| `RUN006` | error | A steady solve that did not converge to the tolerance. |
| `RUN007` | error | A verification check of the case failed (order, error, reference or benchmark band, mass balance). |
| `RUN008` | warning | A change of the re-read case file that cannot be applied during a run. |
| `RUN009` | warning | A re-read case file that does not validate; the run goes on with the settings it had. |
| `RUN010` | warning | A restart file in another cell or face order: the continuation is not bit-identical. |
| `RUN011` | error | `--restart latest` found no restart file in the output directory. |
| `RUN012` | note | No benchmark of this hardware: the estimate has no wall time. |
| `RUN013` | error | An output file could not be written. |
| `RUN014` | error | The solution diverged (a value that is not finite, or a velocity above the speed of light); see `divergence.md` (D63). |
| `RUN015` | note | A setting changed by an entry of `[[schedule]]` (D128): key, old and new value. |
| `RUN016` | note | The diagnosis of a steady run at `[run.limits] diagnose_at` (default 2000 iterations): the trend of each residual, the verdict and advice (D198). |
| `RUN017` | warning | Stopped by the diagnosis: the steady run is not on its way to the tolerance within its iteration budget (`[run.limits] diagnosis = "stop"`). |
| `RUN018` | warning | Stopped at a study budget (`[run.limits] study_cell_hours`, `study_gpu_hours`, `study_output`). |
| `RUN019` | error | A study budget is already spent by the earlier runs of the study (`study_budget.jsonl`): the run does not start. |
| `RUN020` | warning | The estimate of the run (D81) does not fit into what is left of a study budget. |
| `RUN021` | warning | A steady iteration budget above 10 000 iterations: a steady case needs hundreds, at most a few thousand; look at the run after 2000 to 3000 iterations instead. |
| `RUN022` | note | Stopped through the live control port (`run.stop`): restart file, final output, exit code 3 (L19). |
| `RUN023` | note | A setting changed through the live control port (`run.set`): key, old and new value, with the equivalent `[[schedule]]` entry (L19). |
| `RUN024` | warning | A setting asked for through the live control port that cannot be applied (not valid for the case at that point); the run goes on with the settings it had. |
| `RUN025` | note | A setting changed by re-reading the case file (`.read_toml_N`, `[run] reread_every`): key, old and new value (D40, D214). |
| `RUN026` | error | A `rows` request of the live control port names a table the run does not write (`tables` lists them): the name is the file name without `.csv`, such as `residuals` or `monitors` (D425). |
| `RUN027` | error | `[initial.from]` cannot be used: a file is missing or of another kind, the fields file lacks a field the case needs, the transfer file is for other meshes (cell counts), its overlaps do not close against the two meshes within `closure`, or the case is transient, restarts, runs on ranks or starts from potential flow; the message names which. |
| `RUN028` | note | The case starts from the fields of a run on another mesh (`[initial.from]`), handed over by the conservative overlap transfer: the closure of the overlaps (the largest share of a cell that the other mesh does not cover) and the cells whose gradient the limiter cut. |
| `RUN029` | note | An iteration or step took much longer than the ones before: the phase that took the time and the likely reason. |
| `RUN030` | error | The directory holds no run time analysis (`timing.json`): not the output directory of a flow run, or one of a version before the analysis existed. |
| `DIV001` | note | Divergence cause: the Courant number near the failing cells is large; reduce the time step. |
| `DIV002` | note | Divergence cause: under-relaxation factors too large for the case. |
| `DIV003` | note | Divergence cause: poor cells (skewness, non-orthogonality, volume ratio) at the failing cells. |
| `DIV004` | note | Divergence cause: a boundary condition next to the failing cells. |
| `DIV005` | note | Divergence cause: the run failed within its first steps or iterations, from the initial state. |
| `DIV006` | note | Divergence cause: a linear solve that stopped at its iteration limit. |
| `DIV007` | note | Divergence cause: SIMPLEC with a pressure equation that the linear solver cannot solve; SIMPLE has the better conditioned equation. |
| `BAL001` | warning | A relative mass imbalance of a step or iteration above `[balance] tolerance_step` (D89). |
| `BAL002` | warning | A relative mass imbalance over the run above `[balance] tolerance_run` (D89). |
| `BAL003` | warning | A numerical dissipation of kinetic energy below `[balance] tolerance_energy`: the discretisation adds energy (D90). |
| `BAL004` | warning | The first-law balance of the domain or of a region (E_in − E_out + E_source + E_work − dE/dt, less the numerical dissipation of kinetic energy, which BAL003 checks) above `[balance] tolerance_energy` relative to its largest term: an energy that the ledger does not account for. |
| `STAT001` | warning | The averaging window of a statistic of `[output.statistics]` is too short: the batch means are correlated (lag-1 autocorrelation above 0.3), so the confidence interval of the mean is too narrow; run longer or use fewer batches (D71). |
| `LIM001` | note | A feature in use is graded partial or unverified on the verification status page (docs/verification/status.md); the message names its first gap. |
| `LIM002` | note | A feature in use ran outside its validated range (first-cell y⁺, Reynolds, Prandtl or Courant number, skewness), as `range` of docs/verification/features.toml gives it. |
| `LIM003` | note | A steady solve that stopped before its tolerance (iteration limit): the result may still change with more iterations. |
| `LIM004` | note | One mesh only: the discretisation uncertainty is not estimated (a level sweep gives the GCI, D67). |
| `LIM005` | note | The GPU backend ran on a device that is not in the list of verified devices (Tesla T4 so far). |
| `LIM006` | note | Automatic mesh remediation (D50, MESH002) changed the schemes on poor faces: first order there. |
| `LIM007` | note | A transient conjugate run with thermal acceleration of its solids (D213): the history before `physical_from` is not physical (the solids' time ran faster, their swing was too large); the end state and later cycle means are. |
| `LIM008` | note | An operator a feature in use needs is not exact on some cells (MESH005, MESH006, D236): the feature does not converge with the mesh there. |
| `LIM009` | note | A cycle-averaged conjugate run (D204): the solids carry the steady temperatures of the cycle-mean heat transfer (with `solid = "transient"` a history under it, marched in large steps), and each fluid phase ran with the wall temperatures held: the swing of the wall temperature over a cycle is in the result only as the estimate of `skin` or from `resolved_cycles`. |
| `LIM010` | note | A frozen-flow run (D118): the flow was held during the march, so its history is that of the settled flow at the temperatures of the last freeze or refresh; exact for a flow that does not depend on the temperature. |
| `LIM011` | note | Wall functions on the walls of cut bodies (L13 stage 2c, D229): the first-cell distance is the exact distance of each cut or merged cell to the body, so the first-cell y⁺ varies with the cut fraction from cell to cell along the wall; the message gives the smallest, mean and largest y⁺ of every body (the map is the `y_plus` of the wall output). |
| `LIM012` | note | A large-eddy simulation of two fluids (`[les]` with `[vof]`, step 38, LM3) leaves out terms of the filtered equations at the interface: the message names each one, the subgrid flux of the volume fraction and the subgrid surface tension where `[les.interface]` does not model them, and always the subgrid correlation of the velocity with the time derivative of the momentum and the subgrid part of the viscous stress where the viscosity jumps, which have no model. |
| `ADJ001` | error | A run that the adjoint (`adjoint.solve`, L17) does not cover yet: time steps, several ranks, turbulence, energy or scalars, a variable density, two phases, periodic boundaries, convective outlets, rotating zones, porous regions, sources, buoyancy, a moving mesh, or a limiter without a smooth derivative. |
| `ADJ002` | error | An objective of `[adjoint]` that is no monitor of the case, or a monitor without a smooth derivative (`min`, `max`, a heat flow). |
| `ADJ003` | error | A parameter of `[adjoint]` that is not a number in the case file, or that changes the mesh, a boundary kind or the scheme (the derivative by the shape is a later stage). |
| `ADJ004` | error | The flow under the adjoint is not a solution of the steady equations: the solver stopped above its tolerance and Newton's method did not bring the residual down. A flow that is not steady has no steady derivative. |
| `ADJ005` | warning | The linear solve of the adjoint stopped at `[adjoint] max_iterations` above its tolerance; the derivatives carry an error of about that size. |
| `TOOL001` | error | A tool id that the registry does not have (with the nearest id as a hint); `foehn commands` lists them. |
| `TOOL002` | error | A tool input that does not match the input schema of the tool (unknown field, wrong type, missing field). |
| `TOOL003` | warning | The journal of tool calls (D197) could not be written: the calls run, but the journal misses them. |
| `TOOL004` | error | A script to replay (`foehn run --script`) that cannot be read: not a file of JSON lines, or without calls. |
| `TOOL005` | warning | A replayed call (`foehn run --script`) that ended with another status or exit code than in its record; the replay stops there unless `--keep-going`. |
| `TOOL006` | error | A series of `result.page` that the run directory does not have, or a cursor that does not belong to it; the call without `series` lists the series. |
| `TOOL007` | error | A request to the live control port of a run (`run.status`, `run.stop`, `run.set`) that cannot be made or is refused: no run listens in the directory, the token is wrong, or the setting cannot be changed during a run (L19). |
| `TOOL008` | error | A settings search (`study.settings`, D566) that cannot start: no budget of `evaluations`, a setting that is not a case key or has no other value, objectives without a cost, no quantity to judge the answer by, or a reference or baseline run that does not run to its end. |
| `TOOL009` | error | Designs that `study.propose` cannot go on from: no parameter or objective, a name given twice, bounds the wrong way round, too many parameters, or an evaluated design outside the bounds or without a finite objective. |
| `SES001` | error | A case that a flow session (`session.open`, D105) does not hold yet: a level or time-step sweep, MPI ranks, solid regions, a spray, chemistry, radiation, two-phase models, a moving or sliding mesh, a schedule, an analytic solution, a restart file or an adaptive time step; `flow.run` runs it. |
| `SES002` | error | A flow session id that is not open in this process (closed, never opened, or opened on another thread); `session.list` lists the open ones. |
| `SES003` | error | A field of a flow session that does not exist, cannot be set (cell geometry, ν_t), has the wrong number of values (one per cell) or a value that is not finite or out of range. |
| `SES004` | error | A snapshot of a flow session that does not exist; `session.info` lists the snapshots. |
| `COR001` | error | A model-correction field (`[corrections]`, D104) that cannot be used: a correction of the turbulence equations in a laminar case, `omega` with a k-ε model or `epsilon` with a k-ω model, β < 0, a file without the correction fields or with another number of cells than the mesh, or the same correction given twice. |
| `DATA001` | error | A training-data export (`post.dataset`, D106) that cannot be written: the fields file cannot be read, a field asked for is not in it, its fields do not match the cells of the mesh, or the run has no fields file. |
| `MCP001` | error | `foehn mcp` started without `--read-root` and `--write-root`, or with an action table (`--policy`) inside a write root, where a tool could rewrite it. |
| `MCP002` | error | A run started through MCP without `[run.limits] max_wall_time` and `max_output`; the fix sets them with `set`. |
| `MCP003` | error | A call that the action table of the project (`foehn-mcp.toml`) refuses: start a run, exceed the estimate caps, write outside the write roots, overwrite results, publish. |
| `MCP004` | error | A call that the person declined when the server asked for approval. |
| `MCP005` | error | A call that needs the person's approval (`ask`), from a host that cannot ask (no MCP elicitation); the person allows it in `foehn-mcp.toml` or uses a host that asks. |
| `MCP006` | error | The action table `foehn-mcp.toml` cannot be read or written: not TOML, an unknown action kind or setting. |
| `STR001` | error | A structural case or model that is not valid: an unknown key or a wrong value, a point that is not a node, a beam without length, a missing material or section, non-positive properties. |
| `STR002` | error | The stiffness of a structural case is singular: the structure can move freely (a missing support or clamp, or a mechanism); the message names the first free unknown. For the modes of a free structure give a negative `shift`. |
| `STR003` | warning | A modal analysis may have missed modes: the Sturm count (the inertia of K − σM) finds more eigenvalues in the range than Lanczos returned, or Lanczos stopped above its tolerance. |
| `STR004` | error | The clamp fit (D290) cannot reach the measured frequency: it lies at or above the frequency of the rigidly clamped model (the model is too soft), or the mode does not depend on the spring. |
| `STR005` | error | The march of a solidifying part (`[solidification]`, step 41) did not converge in a step: the out-of-balance forces stayed above `tolerance`, or the iterative solver stopped. Take more steps (`steps_per_file`, `cool_steps`), check that the supports hold the solid that is there, or give the material some `hardening`. |
| `STR006` | error | A large-deflection solve of the structural solver (`[analysis] large_deflection`, step 41) did not converge in a load step. Take more `load_steps`, check the supports and the size of the loads; a part loaded past its buckling load needs an `imperfection` to leave its plane. |
| `STR007` | error | A buckling analysis of the structural solver (`[analysis] buckling`, step 41) found no factor: the loads compress nothing (tension stiffens the part), there is no load, or the eigenvalue iteration broke down. |
| `SPH001` | error | A particle case (L56) that is not valid: an unknown key or a wrong value, a shape without size, a surface file that cannot be read or is not closed, nothing that moves and no `max_speed`. |
| `SPH002` | error | The start of a particle case cannot be built: no particle fits into the fills at this `spacing`, there are more particles than the lists can number (2²⁷), or the `domain` has too many search cells. |
| `SPH003` | error | A particle run stopped: a particle became faster than the speed of sound of the run (ten times `max_speed`), or none is left in the domain. Give the largest speed you expect as `sph.max_speed`, or a smaller `time.courant`. |
| `SPH004` | warning | Particles left the domain of a particle run and were removed: a wall has a hole or is thinner than the kernel, liquid flies over an open tank, or the `domain` is too small. |
| `SPH005` | error | The GPU of a particle run (`run.backend`) is missing or failed: this foehn is built without the backend, there is no such GPU or driver, the kernel module is not built, or the GPU memory is full. |
| `SPH006` | error | The restart file of a particle run cannot be read or written, or belongs to another case: spacing, kernel, density, walls and `max_speed` must be those of the run that wrote it. |
| `SPH007` | error | Particles in a flow (`[sph]` of a volume-of-fluid case) that cannot be coupled: a key is missing or wrong, liquid or gravity of the two cases differ, a side of the zone is too near to the edge of the mesh, or the case has a model that does not go with them. |
| `SPH008` | error | Wall slip of the particles (`[wall.slip]`) that is not valid: a friction below 0, or beside what it does not go with yet (several fluids, `[[refine]]`, `[[nozzle]]`, `[energy]`, a turbulence model, wall functions, an explicit viscous step, a liquid without viscosity). |
| `POUR001` | error | A pour file (step 42) that is not valid or that the chosen solver cannot take: an unknown key or a wrong value, a nozzle without a material, for the volume of fluid also several materials; or a run of it that is not there or stopped. |
| `MEL001` | error | An invalid melting material (`[materials.<name>.melting]`, step 41): a latent heat that is not > 0, neither or both of `temperature` and the pair `solidus` and `liquidus`, a solidus that is not below the liquidus, a `path` without its `solvent_temperature` and `partition` or its `table`, a `solute` without the path `lever` or `scheil` or with values out of range; or an `[energy.melting]` with values out of range or in a case without a material that melts. |
| `MEL002` | error | A setting that does not work with melting and solidification yet (step 41): a steady run, a turbulence model, a Runge–Kutta scheme, a moving mesh, rotating zones, a variable density, species, scalars, sprays, a `[fluid]` that melts beside `[vof]` (there the phase melts, `[[vof.phase]] melting`), two phases that melt, the sharp front, a `path` other than linear or `[energy.melting.casting]` in a phase, two fluids, radiation, porous regions of a melting material, an accelerated, cycle-averaged or frozen-flow energy march, a conductivity per direction, or ranks. |
| `MEL003` | warning | The liquid fraction was still moving by more than `[energy.melting] tolerance` when an energy solve reached `iterations`: the properties at the front lag the solution in those steps; use a smaller time step or more iterations. |
| `RHE001` | error | An invalid viscosity law (`[materials.<name>.rheology]`, step 41, stage P1): a value its `model` needs is missing or not > 0, a key of another model, a `shift` without its values or `reference_temperature`, limits that do not fit (`min` < `max`, 0 < `relaxation` ≤ 1), `[fluid] viscosity` beside the law, or `[analytic] type = "law-slit"` for a fluid without a law. |
| `RHE002` | error | A setting that does not work with a viscosity law yet (step 41, stage P1): a turbulence model, `[les]`, `[vof]`, `[two_fluid]`, `[species]`, `[regions]`, a material that melts, a variable density, a Runge–Kutta scheme, the coupled algorithm or several ranks. |
| `SLP001` | error | An invalid friction law of a wall (`[boundary.<name>.slip]`, step 41): neither `friction` nor both of `consistency` and `index`, or both forms at once, a negative friction, or an `index` outside 0.1 to 3. |
| `SLP002` | error | A setting that does not work with partial slip at a wall yet (`[boundary.<name>.slip]`, step 41): a turbulence model, `[les]`, `[two_fluid]`, a variable density, `[immersed]` bodies, a material that melts, a `mass_flux` through the wall, a Runge–Kutta or the Crank–Nicolson scheme, the coupled algorithm or several ranks. |
| `PVT001` | error | An invalid law of the specific volume of a phase (`[vof.phase.pvt]`, step 41, stage P3): a value its `model` needs is missing or not > 0, a key of the other model, an `expansion` without `reference_temperature`, or a melt that is denser than the solid at the transition. |
| `PVT002` | error | A setting that does not work with a phase that can be compressed (`[vof.phase.pvt]`, step 41, stage P3): a `pvt` table in both phases, a phase without a `rheology` table, a volume that follows the temperature without `[energy]`, or `[vof.phase_change]`. |
| `CRY001` | error | An invalid crystallisation of a phase (`[vof.phase.crystallisation]`, step 41, stage P4): a value its `model` needs is missing or not > 0, a key of the other model, an `exponent` below 1, a `glass_temperature` − 30 K that is not below the `melting_temperature`, an `ultimate` outside (0, 1], a negative `heat`, or a viscosity factor without all three of its numbers. |
| `CRY002` | error | A setting that does not work with a phase that crystallises (`[vof.phase.crystallisation]`, step 41, stage P4): a table in both phases, a case without `[energy]` or without `[time]`, a `viscosity_factor` in a phase without a `rheology` table, `[vof.phase_change]`, `[energy.cycle]`, or several ranks. |
| `MLD001` | error | An invalid `[mould]` (step 41, stage P5): `thickness`, `conductivity`, `density`, `specific_heat`, `coolant_temperature`, `coolant_coefficient`, `initial` or `ejection_temperature` missing or not > 0, `open_time` below 0 or without `start_from`, `ejection_share` outside 0 to 1 or without `ejection_temperature`, `layers` outside 1 to 1000, no `walls`, a name in `walls` that is no wall boundary of the case or of the mesh or appears twice, or a `[boundary.<name>.energy]` table for a wall of the mould. |
| `MLD002` | error | A setting that does not work with `[mould]` (step 41, stage P5): a case without `[energy]`, `[time]` or a filling (`[vof]`), `[run] restart`, `[energy.cycle]`, `[regions]`, or several ranks. |
| `MLD003` | error | `[mould] start_from` names a folder whose `mould_walls.csv` cannot be read or does not fit: a wall that is not in `walls`, another number of faces or of layers, or a temperature that is no number > 0. |
| `FIB001` | error | An invalid `[fibres]` (step 41, stage P6): no `interaction` or one below 0, an `aspect_ratio` that is not above 1, or an `initial` orientation whose trace is not 1 or that has a negative principal value. |
| `FIB002` | error | A setting that does not work with `[fibres]` (step 41, stage P6): a case without `[time]`, `[species]`, `[regions]`, or several ranks. |
| `CUR001` | error | An invalid cure of a phase (`[vof.phase.cure]`, step 41, stage P7): no `rate` and no `autocatalytic_rate` above 0, a rate or an energy below 0, an exponent that is not above 0, an `initial` cure outside 0 to below 1 or not below the `gel` point, an `induction_time` that is not above 0, a `gel` point without `viscosity_c1`, or a key that belongs to a rate the table does not have. |
| `FOM001` | error | An invalid foam of a phase (`[vof.phase.foam]`, step 41, stage P8): a key that is not above 0, a surface tension below 0, or bubbles at the start that take more than a tenth of the volume of the melt or hold more than half of its gas. |
| `FOM002` | error | A setting that does not work with a phase that foams (`[vof.phase.foam]`, step 41, stage P8): a case without `[time]`, a phase without a `rheology` table or a second one, a `pvt`, `cure`, `crystallisation` or `melting` table of the same phase, `[vof.phase_change]`, `[vof.preform]`, `[energy]`, `[mesh_motion]`, or several ranks. |
| `CUR002` | error | A setting that does not work with a phase that cures (`[vof.phase.cure]`, step 41, stage P7): a case without `[energy]` or `[time]`, a `gel` point without the `rheology` table of the phase, a `cure` table in both phases, a `crystallisation` table of the same phase, `[vof.phase_change]`, or several ranks. |
| `BOD001` | error | A body moved by forces (RV1, `[[bodies]]`) that is not valid: an unknown or missing key, a spring element with keys of another type, a spring law that names an element not defined or uses one twice, a damper, friction or expression inside a series stack, a table whose force decreases, a stop below the seat, or a restart file of other bodies. |
| `CIR001` | error | A circuit case (SF7b) that is not valid: an unknown key or a wrong value, a tube to a node that does not exist, a circuit without a pressure or drum node, a drum above the critical pressure, a CHF table that is not complete. |
| `CIR002` | error | The Newton solve of a circuit did not converge or stalled: give start flows (`start_flow`) near the expected ones, check that every part of the circuit reaches a pressure or drum node, and that the flow can carry the heat. |
| `CIR003` | warning | A state of a circuit left the range of the IAPWS-IF97 properties (the pressure fell below 1 kPa, or the enthalpy of a tube reached 4.1 MJ/kg): too much flow for the pressure level, or too little flow for the heat. |
| `CIR004` | warning | The critical heat flux ratio q_CHF/q of a tube segment is below the margin of the case (`chf_margin`, default 1.3); below 1 the wall is beyond the CHF and its temperature is that of vapour convection (Dougall-Rohsenow). |
| `CIR005` | error | A `[circuits]` table (SF7c) that is not valid: no energy equation, a transient case (SF18), a boundary that is not a wall or carries its own energy table, a tube that is not in the circuit file, a tube axis that does not span the faces of its boundary. |
| `CIR006` | warning | The water and steam circuit behind the walls (SF7c) is not converged with the flow: the coupling residual is above `[circuits] tolerance` at the end, or a circuit solve failed during the run and the water side of the solve before was kept. |
| `GEN001` | error | An error without a more specific code. |

## Engine API (D86)

The tool registry (`foehncraft-tools`, above) sits on `foehncraft_flow::engine`,
and the command line and the Python module call only the registry
(`cargo xtask layering` checks it); a Rust
program (and the Python package, D61, through its native module) drives
a run the same way:

```rust
use foehncraft_flow::engine::{self, RunOptions, Roots};

let case = engine::load(path, &["fluid.viscosity=1e-3".into()], &Roots::default())?;
let opts = RunOptions::default();               // interrupts, build info, roots
let stop = opts.interrupts.clone();              // stop.request_stop(StopSignal::Api) from another thread
let out = engine::run(&case, "cavity", dir, &opts, |line| eprintln!("{line}"))?;
std::process::exit(out.exit_code());             // out.summary is the result.json object
```

| Item | Purpose |
|---|---|
| `load(path, sets, roots)` | Reads a case with overrides, inside the roots. |
| `check_file(path, sets, roots, dir, build)` | The check report (never fails: every problem is a diagnostic). |
| `estimate(case, dir, build)` | The estimate (D81). |
| `run(case, name, dir, opts, log)` | Runs; writes `result.json` and `run.jsonl`; returns the outcome (report and summary). |
| `Interrupts` | `request_stop`, `request_restart`, and the flags a signal handler sets. |
| `Observer::new(f)`, `RunOptions::observer` | `f` sees every row of the run record (`run.jsonl`) as it is written: the hook of the Python callbacks; it only reads, so results do not change. |
| `latest_restart(dir)` | The newest restart file. |
| `read_result(dir)` | `result.json` of an earlier run. |
| `diag::of_error(&e)` | The diagnostic of an error. |

## Tool registry (D196)

Every engine function a front end can call is a tool of the crate
`foehncraft-tools`, with a stable id (`area.verb`, dotted lowercase), a
contract version, a typed input and output whose JSON Schemas come from
the same structs, a category and an action kind (`read`, `write-files`,
`start-run`; D198). The catalogue is [tools.md](tools.md) (generated by
`foehn commands --markdown`; a test fails when it is out of date). The
clap commands build the typed input of their tool and call it, so their
text, `--json` objects and exit codes stay as above; `foehn call` runs any
tool by id from JSON and prints the envelope:

```json
{"format": "foehn.tool-result", "version": 1, "tool": "case.check",
 "tool_version": 1, "status": "finished", "exit_code": 0,
 "result": { ... }, "diagnostics": [], "limitations": []}
```

`result` is the object the clap command prints with `--json` (for
commands whose object has no `format`, the same fields without the
`foehncraft.command` wrapper). `status` and `exit_code` follow the exit
codes above. A call that fails has `result: null` and its diagnostic in
`diagnostics`: an unknown id is `TOOL001` (with the nearest id), an input
that does not match the schema `TOOL002`. `limitations` carries the
limitations of the tool's output (D199, above): those of the result
summary for `flow.run` and `result.read`, empty for a tool whose output
has none; like the summary's, they change neither `status` nor the exit
code. A breaking change of a tool's input or output raises its version.
Human text of a tool goes to standard error (`--quiet` silences it).

## Journal and replay (D197)

With `--journal FILE` on any command (or the environment variable
`FOEHN_JOURNAL`, which the Python package reads too), every tool call is
appended to the journal as one JSON line (`foehn.journal`): a header with
the version and commit, then per call `seq`, `date` (when it ended), `via`
(`cli`, `python`), `tool`, `tool_version`, `input` (the typed input: the
input after parsing, defaults filled in), `status`, `exit_code`,
`seconds`, and for a failed call its `diagnostic`. A call refused before it
ran (`TOOL001`, `TOOL002`) keeps its input as it came. Calls that a tool
makes itself (the calls of a replay) are not journaled again. A journal
that cannot be written is the warning `TOOL003`; the call stands.

A run started by a call writes that call (tool, version, typed input) into
its run record (`run.jsonl`) as the row `{"type": "call", ...}` after the
header, so the record says how the run was started, also without a
journal.

`foehn run --script FILE` (the tool `journal.replay`) runs the call rows of
a journal or a run record again, in order, in the working directory of the
replay and inside its roots (`--read-root`, `--write-root`). Refused calls
are skipped. Each call is compared with its record (status and exit code;
a row without them is expected to finish); the replay stops at the first
call that differs (`TOOL005`) unless `--keep-going`, and exits 1 when one
did. The output is `foehn.replay`: every call with its recorded and
replayed status, and the counts replayed, skipped and different. A script
that is not JSON lines or has no calls is `TOOL004`.

## MCP server (L18)

`foehn mcp` speaks the Model Context Protocol on standard input and
output: JSON-RPC 2.0, one message per line, nothing else on standard
output; log lines go to standard error (none with `--quiet`). It speaks
the protocol versions 2025-11-25, 2025-06-18, 2025-03-26 and 2024-11-05
and answers with the client's version when it has it, else 2025-06-18.
The guide for people is [agents.md](agents.md).

| Message | Answer |
|---|---|
| `initialize` | server `foehn` with its version, the capability `tools` and short instructions; the client's capability `elicitation` is noted |
| `tools/list` | every tool of the registry in catalogue order: `name` = the tool id (`--names underscore`: the first dot as `_`), `title`, `description` (summary and action kind), `inputSchema` (the input schema of [tools.md](tools.md)), `annotations` (`readOnlyHint` for tools of kind read, `destructiveHint` otherwise, `openWorldHint` false) |
| `tools/call` | the envelope `foehn.tool-result` of the call as `structuredContent` (protocol 2025-06-18 or newer) and as text after a first line with the status, exit code, limitations and the first diagnostic with its fix; `isError` when the status is `error` |
| `notifications/cancelled` | the running call is asked to stop (a run writes a restart file and the final output, exit code 3); a queued call is dropped |
| `ping`, `resources/list`, `prompts/list` | empty answers |
| server → client `notifications/progress` | for a call with a `progressToken`: the outer iteration or time step of a run, at most one a second |
| server → client `elicitation/create` | the approval question of a call (below); the answer `allow-once`, `allow-always`, `refuse-once` or `refuse-always` |

Calls that write or start a run run one after another on one worker.
Calls of the kinds `read` and `control` do not wait for it: they run at
once on a thread of their own, so a running `flow.run` can be watched
(`run.status`, `result.page`) and steered (`run.set`, `run.stop`, see
[the control port](#live-control-port-l19)). Before a call of a tool that
is not of kind read or control, the server asks the tool what it would write
(`effects`: the output folder or files, for a run its estimate, D81, and
its `[run.limits]`) and the action table (`--policy`, default
`foehn-mcp.toml`, outside every write root) what to do. The kinds are
`start-run`, `exceed-estimate` (the estimate over a cap of `[estimate]`:
`max_cells`, `max_host_memory`, `max_output`, `max_wall_time`),
`write-outside-root`, `overwrite-results` and `publish`, each `default`,
`allow`, `ask` or `refuse` (defaults: ask, ask, refuse, ask, refuse). An
"always" answer is written into the table; the table is read at every
call. A run without `[run.limits] max_wall_time` and `max_output` is
refused (`MCP002`) with the fix; a refused call (`MCP003`), a declined
question (`MCP004`) and a question the host cannot ask (`MCP005`) run
nothing. Every call is journaled with `"via": "mcp"` (D197); an approved
call carries `approval` (`kinds`, `by`: `person` or `action table`,
`answer`); `foehn run --script` skips the refused calls.

### `result.page`

The histories of a run, paged by cursor (D198 (e)): `{"dir": …}` lists
the series of the run folder (`available`: the CSV files by name without
`.csv`, and `record` for the rows of `run.jsonl`, each with its row count
and columns); `{"dir": …, "series": "residuals", "limit": 200}` returns
`foehn.result-page` with `columns`, `rows` (numbers where a cell is one),
`first`, `total` and `next_cursor` (`"residuals:200"`, none on the last
page), which the next call passes as `cursor`. For `record`, `types`
filters the rows (`iteration`, `table_row`, …). An unknown series or a
cursor of another series is `TOOL006`. Fields are never paged: their
files are named in the result summary.

## Live control port (L19)

A run started with `foehn flow --control-port`, or by any `flow.run`
through `foehn mcp`, listens on a TCP port of the loopback interface
(`127.0.0.1` only, an operating-system port) and writes two files into its
output directory: `control.json` (`foehn.control`: `host`, `port`, `pid`,
`token_file`) and `control.token` (128 random bits as hexadecimal text; on
Unix readable by its user only, mode 0600). Both are removed when the run
ends, so a directory without `control.json` has no run that can be
steered. The tools `run.status`, `run.stop` and `run.set` ([tools.md](tools.md))
find the port there; they need the directory inside the read roots
(`run.status`) or the write roots (`run.stop`, `run.set`).

The protocol is one JSON object per line, one request and one answer per
connection, the token in every request:

| Request | Answer |
|---|---|
| `{"token": …, "op": "status"}` | `foehn.run-status`: `state` (`running`, `finished`), `pid`, `wall_time`, `stop_requested`, `last` (the last `iteration` or `step` row of the run record: residuals, linear iterations), `control` (what the run did with the requests so far), `pending` |
| `{"token": …, "op": "stop"}` | the run stops at the end of the current iteration or step, as at `.stop`: restart file, final output, exit code 3, `RUN022` |
| `{"token": …, "op": "restart"}` | `restart.h5` at the end of the current iteration or step, the run goes on |
| `{"token": …, "op": "tables"}` | `tables`: one entry per `*.csv` of the output directory with `table` (the file name without `.csv`), `file` and `rows_total` (D425) |
| `{"token": …, "op": "rows", "table": "monitors", "after": N}` | `table`, `file`, `rows_total`, `lines` (the CSV rows after the first `N`, at most 20 000; `more` when there are others) and, when `N` is 0, `header` (the comment lines and the header row). Read from the file: a row is answered once it is on disk (every log line, D425), a last line still being written is left out, and the solver is never held up. A table the run does not write is `RUN026`. |
| `{"token": …, "op": "set", "set": {"key": value}}` | the settings are queued (`queued`); only the keys a re-read of the case file may change (D40), never `run.limits.*`: a run's limits are the person's, an assistant cannot raise its own |

Everything is applied after an iteration or step, like the control files
(D76), so a result never depends on when a request arrived within one. A
queued setting is checked against the case when it is applied: one that
does not fit (for example a relaxation below 1 in a transient case with one
outer iteration) is `RUN024` and left out, the run goes on with what it
had. Each outcome is an `event` row of the run record (`RUN023`, `RUN024`)
and an entry of `control` in the status, with the equivalent
`[[schedule]]` entry (`at_iteration` or `at_step` = the next iteration or
step), so that a person can reproduce a steered run from its case file.
A wrong or missing token, a bad request and a run that is gone are
`TOOL007`.

The live calls are in the journal like every call; `foehn run --script`
skips them (they act on a process that is gone), and a replayed `flow.run`
runs to its end, not to the step where an assistant stopped it: a stopped
run ends with exit code 3, so the replay reports that call as different
unless the run record's `RUN022` stop is reproduced with a `max_steps`
limit or a schedule.

## Python package (D61)

`python/foehncraft` on the same engine (native module
`foehncraft._native`, `crates/foehncraft-py`), or on `foehn --json`
(`backend="cli"`). The native functions exchange the JSON formats of the
command line: `check(path, sets, out)` (`foehncraft.check`),
`run(path, sets, out, observer, log)` (`foehncraft.result`),
`material_database(name, temperature, pressure)` (`foehncraft.materials`),
`case_schema()` (D77), `codes()` (D78), `resolved(path, sets)` (the
resolved case as TOML), `expression(source, env, allowed, points, base)`
(values of an expression); errors are `FoehncraftError(code, message)`.
Each of these functions is a one-line wrapper of its tool of the
registry (D196); `call(id, input, observer, log)` runs any tool by id
from JSON text and returns the envelope, `commands()` the catalogue. In
the package: `foehncraft.call("case.check", case=path)` and
`foehncraft.commands()` (through `foehn call` without the native module).
The Python API is in [recipe 33](recipes/python.md#python-api).

## C-free core (D87)

`foehncraft-flow` without default features (no HDF5) depends on no C
library: `python3 -m tools.check.c_free` checks the dependency tree in CI. HDF5
(output and restart) and METIS (partitioning) are optional.
