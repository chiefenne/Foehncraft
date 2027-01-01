# Particle cases (`examples/cases/sph/`)

Part of the [Case catalogue](../cases.md): liquids as particles, without a mesh (smoothed particle hydrodynamics, L56, [step 40](../requirements/step40-sph.md)). A particle case is a TOML file of its own, run by the tool `sph.run` (`foehn call sph.run --input <file>.json`, inputs in [`examples/cases/tools/`](tools.md)).

| Case | What it is | Particles | Discussed in |
|---|---|---|---|
| `still_water.toml` | water at rest in a tank (2D): it stays at rest with the hydrostatic pressure | 1 250 | [step 40](../requirements/step40-sph.md) |
| `still_water_parts.toml` | the same water with the floor and the two sides named as parts of the wall: the push on each part, its wetted share, exact values | 1 250 | [gallery 671](../gallery/particles.md#sph-wall-loads) |
| `sealed_air_space.toml` | a wall of water between two air spaces of a closed tank (2D): the smaller space is counted as closed off from the air until the water falls apart | 1 200 | [gallery 671](../gallery/particles.md#sph-wall-loads) |
| `water_column.toml` | a water column collapses in a tank (2D), Martin & Moyce 1952 | 6 498 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `rotating_cylinders.toml` | oil between a standing and a turning cylinder (2D), exact velocity and torque | 5 884 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `rotating_cylinders_paste.toml` | a paste with a yield stress between the same cylinders (2D): it shears beside the turning one and stands farther out, exact velocity and torque | 5 884 | [gallery 672](../gallery/particles.md#sph-flow-laws) |
| `paste_heap.toml` | a block of paste slumps on a plate and comes to rest as a heap (2D), exact shape at rest | 800 | [gallery 672](../gallery/particles.md#sph-flow-laws) |
| `rotating_cylinders_slip.toml` | thick oil that slides along a turning and a standing cylinder against a friction (2D), exact velocity, slip and torque | 1 492 | [gallery 687](../gallery/particles.md#sph-wall-slip) |
| `paste_slides_down.toml` | a block of stiff paste slides down a smooth slope as a whole (2D), exact speed | 400 | [gallery 687](../gallery/particles.md#sph-wall-slip) |
| `drum_with_bars.toml` | three bars turn in a drum half full of oil (2D) | 4 738 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `drum_with_fine_bars.toml` | the same drum with fine particles that move with the bars | 3 189 | [gallery 497](../gallery/particles.md#sph-fine-zones) |
| `gear_in_oil.toml` | a spur gear turns in an oil bath (3D), churning torque | 71 929 | [gallery 499](../gallery/particles.md#sph-gear) |
| `gear_fzg_wheel.toml` | one gear wheel of a second measured rig churns in oil (3D), loss torque against the measured one | 15 303 | [gallery 553](../gallery/particles.md#sph-gear-second-rig) |
| `gear_fzg_pair.toml` | the pair of gears of that rig, both scaled to 98 % (3D), loss torque at the shaft of the wheel | 28 134 | [gallery 553](../gallery/particles.md#sph-gear-second-rig) |
| `disc_in_housing.toml` | a disc turns under water in a closed housing (3D), boundary layers thinner than the particles, measured torque | 3 248 | [gallery 521](../gallery/particles.md#sph-disc) |
| `two_layers.toml` | water under air at rest in a closed tank (2D): two fluids as particles, each with its hydrostatic pressure | 2 500 | [gallery 556](../gallery/particles.md#sph-two-fluids) |
| `sloshing_two_fluids.toml` | water sloshes under air in a closed tank (2D), both as particles; the period of the linear theory of two fluids | 10 000 | [gallery 556](../gallery/particles.md#sph-two-fluids) |
| `sloshing_heavy_gas.toml` | the same tank under a gas a fifth as heavy as the water, over a reference density and from a shaken start: the wave keeps 88 % of its height over a period | 10 000 | [gallery 580](../gallery/particles.md#sph-reference-density) |
| `gear_in_oil_and_air.toml` | the gear of `gear_in_oil.toml` with the rest of the housing full of air as particles (3D) | 219 335 | [gallery 556](../gallery/particles.md#sph-two-fluids) |
| `drop_swings.toml` | a drop of water swings by its surface tension in no gravity (2D), the period of Rayleigh 1879; at rest with `stretch` at zero, the pressure γ/R | 5 024 | [gallery 571](../gallery/particles.md#sph-surface-tension) |
| `drop_swings_3d.toml` | the same as a ball (3D), 10 particles over the radius | 4 224 | [gallery 571](../gallery/particles.md#sph-surface-tension) |
| `drop_on_wall.toml` | a drop set down on a wall as half a disc takes the contact angle of the wall (2D, no gravity) | 632 | [gallery 571](../gallery/particles.md#sph-surface-tension) |
| `drop_on_wall_3d.toml` | the same as half a ball (3D), 16 particles over the radius | 8 756 | [gallery 571](../gallery/particles.md#sph-surface-tension) |
| `falling_jet.toml` | a jet of water falls out of a round nozzle and leaves the domain (3D): mass, speed and width against free fall | 4 433 at the end | [gallery 666](../gallery/particles.md#sph-nozzles) |
| `pour_row_on_plate.toml` | a row of three nozzles pours a thick syrup onto a plate along a path (3D) | 14 340 at the end | [gallery 666](../gallery/particles.md#sph-nozzles) |
| `rotating_cylinders_hot.toml` | thick oil that its own friction heats between a turning and a standing cylinder (2D) against the exact equations | 5 900 | [gallery 674](../gallery/particles.md#sph-temperature) |
| `honey_on_cold_plate.toml` | hot honey runs out of a slot onto a cold plate and stiffens there (2D) | 3 900 at the end | [gallery 674](../gallery/particles.md#sph-temperature) |
| `drop_into_pool.toml`, `sloshing_water.toml` | the particles of the [coupled cases](flow.md) `sph_drop_into_pool.toml` and `sph_sloshing.toml` | 6 208, 5 000 | [gallery 499](../gallery/particles.md#sph-in-a-flow) |
| `column_on_block.toml` | a water column runs onto a block (3D), the tank of Kleefsman et al. 2005 | 82 350 | [gallery 471](../gallery/particles.md#sph-splashing) |

<a id="particle-case-file-keys"></a>
## Particle case-file keys

All values in SI units; in 2D loads are per metre of depth.

| Key | Meaning |
|---|---|
| `[sph] name` | name of the case (default: the file name) |
| `[sph] dimension` | 2 (x and y) or 3 |
| `[sph] spacing` | spacing of the particles Δx (m), the coarsest with `[[refine]]` |
| `[sph] smoothing` | h/Δx (default 1.45 in 2D, 1.3 in 3D); the kernel ends at 2h |
| `[sph] stabilisation` | `riemann` (default) or `delta` |
| `[sph] limiter` | η of the Riemann dissipation (default 3) |
| `[sph] delta`, `alpha` | density diffusion and artificial viscosity of `delta` (default 0.1 and 0.02) |
| `[sph] shifting` | particle shifting inside the liquid (default true) |
| `[sph] start` | `lattice` (default, exact for boxes on the lattice), `packed` (relaxed onto round and STL shapes) or `shaken`: every particle is moved off the lattice by up to a fifth of its spacing, the same way in every run, and then packed. A box full of particles keeps the rows of the lattice when it is packed; shaken it has none, and two fluids that shear along their surface lose less of their motion in the first moments |
| `[sph] reference_density` | for a container full of fluids (kg/m³, default 0: none): the pressure of the particles counts from the weight of a fluid of this density, so that every fluid feels its weight less that of the reference. The walls get the weight of the reference back in their loads, and the particle files hold the whole pressure. Give the density of the lightest fluid: it then stands under the start pressure alone, not under its own weight, and a wave under a heavy gas keeps its height. Needs a container without a free surface and a `[fluid] pressure` (100 Pa will do) unless the lightest fluid is a gas; not with `surface_tension`, not for particles inside a finite-volume flow |
| `[sph] precision` | pair sums in `f32` (default) or `f64`; the state is always 64-bit |
| `[sph] max_speed` | largest speed expected (m/s); the speed of sound is ten times that. Default: 2 √(g H) of the liquid, or the speed of the walls or of the start, or that of free fall from a nozzle onto the lowest wall |
| `[sph] domain` | `[[x, y, z], [x, y, z]]`: particles outside are removed and counted (`SPH004`); default: the containers |
| `[sph] walls` | `slip` (default), `no-slip`, or `wall-function`: the stress of the power law where the boundary layer is thinner than a particle, that of `no-slip` elsewhere; on a turning wall and under a turning liquid the stress of the turning layer, laminar or turbulent |
| `[sph] turbulence` | `none` (default) or `sigma`, the σ model for the eddies smaller than the particles; needs `viscous = "stress"` |
| `[sph] viscous` | `stress`: from corrected velocity gradients, right torques, 1.7 times the time (default with `no-slip` and `wall-function`); `pairs`: along the pairs (default with `slip`); `implicit`: the force of `stress` in an implicit step, so that the time step does not fall with the viscosity (default with a `rheology`). Take it for thick liquids: with water-like ones it only costs time |
| `[sph] gravity` | m/s² |
| `[fluid] density`, `viscosity` | kg/m³, Pa s |
| `[fluid.rheology]` | a flow law in place of `viscosity`: the keys of `[materials.<name>.rheology]` of a flow case ([keys](flow.md)): `model` = `power_law`, `cross`, `carreau_yasuda`, `herschel_bulkley` (yield stress) or `cross_wlf` with their constants. `relaxation` does nothing here. The law reads the shear rate of every particle and an absolute pressure of 1 atm. On the CPU, not for particles inside a finite-volume flow |
| `[fluid] temperature` | K, where the law follows it (default 293.15): the same in the whole fluid and at all times, or with `[energy]` the temperature at the start |
| `[fluid] conductivity`, `specific_heat` | W/(m K) and J/(kg K), constant; every fluid needs them with `[energy]` |
| `[energy]` | the particles have a temperature of their own: heat is conducted between them, comes through walls and the free surface, and a flow law reads the temperature of each particle. `viscous_heating = true` adds the heat of the friction. The density stays constant (no buoyancy). On the CPU, not with `[[refine]]` and not for particles inside a finite-volume flow |
| `[energy.surface]` | the air at the free surface: `ambient_temperature` (K) with a `heat_transfer_coefficient` (W/(m² K)) and an `emissivity` for the heat radiation to surroundings of that temperature (both default 0). Without the table no heat goes through the surface |
| `[fluid] pressure` | start pressure of a container that is full (Pa, default 0), high enough that the pressure falls nowhere below 0 |
| `[fluid] tension` | largest tension the liquid bears (Pa); at more it cavitates and the pressure stays there. Default: any tension. Give the pressure of the air, less that of the vapour (9e4), where fast walls tear the liquid; a small value lets the liquid part from a wall as if air came in there |
| `[fluid] surface_tension` | surface tension of the liquid against the gas beyond its free surface (N/m, default 0: none): the pressure of the tension times the curvature on the free surface. A curved surface needs `[sph] start = "packed"`. The speed of sound of the run is then at least ten times √(γ/(ρ Δx)). With one fluid and a free surface as described. With `[fluids]` the surface between two fluids is instead a stress of the particles, as pair forces that keep the momentum, and at a wall the force of Young's law where the surface meets it; the start may be `packed` or `shaken`. Checked for water and air in 2D; a closed container with a wetting wall needs `[fluid] pressure` (liquid under tension drifts) and a `sph.max_speed` high enough that this pressure hardly squeezes the air (checks: 100 Pa and 4 m/s). Not for particles inside a finite-volume flow |
| `[fluids.<name>]` | a further fluid as particles: `density`, `viscosity` or a `rheology` with its `temperature`, and, if it shall bear any, `tension`. All fluids have the speed of sound of the run. A fluid lighter than a tenth of the heaviest is a gas and bears no tension by default. At most 15 further fluids; not for particles inside a finite-volume flow |
| `[[fill]]` | a `shape` full of liquid, less the walls, with a start `velocity` and `omega` (rad/s) about `pivot`, a solid rotation, and `stretch`: rates of strain along x, y and z about `pivot` (1/s; they add up to zero), which set a drop swinging; `fluid`: the name of the further fluid it holds (default: that of `[fluid]`). Where two fills overlap, the later one holds its fluid |
| `[[nozzle]]` | an opening through which liquid comes in, at most 16: `name`; `shape = "round"` (default) with a `diameter`, or `"slot"` with a `length` along `along` and a `width` (m; in 2D a gap of the `diameter` or the `width`); `position` of its centre (m); `direction` the liquid leaves in (default: that of gravity); `fluid`: the name of a further fluid (default: that of `[fluid]`); `flow` of every nozzle: kg/s (in 2D per metre of depth) or a table `[[s, kg/s], ...]` with straight lines between its points, two points at the same time for a step. A plug of particles in the nozzle moves with the flow and sets each layer free at the opening. Needs a free surface: not with `[[refine]]`, a `[fluid] pressure` or a `reference_density`, nor inside a finite-volume flow |
| `[[fill]] temperature`, `[[nozzle]] temperature` | with `[energy]`: the temperature of this liquid at the start, or as it comes in (K; default that of its fluid) |
| `[[wall]] temperature` | with `[energy]`, one of three: `temperature` (K), or `heat_flux` into the liquid (W/m²), or `heat_transfer_coefficient` (W/(m² K)) with `ambient_temperature` (K) behind the wall. Without them the wall lets no heat through |
| `[wall.slip]` (below its `[[wall]]`) | `friction` β (Pa s/m): a thick liquid slides along this wall with the speed s against the stress τ = β s; μ/β is the slip length. 0 is a wall without friction. The other walls of the case hold the liquid, or let it slide freely with `[sph] walls = "slip"`. Takes the implicit viscous step. On the CPU; not with `[fluids]`, `[[refine]]`, `[[nozzle]]`, `[energy]`, a turbulence model, wall functions, or particles inside a finite-volume flow (`SPH008`) |
| `[[nozzle]] array` | several equal nozzles about `position`: `{ kind = "row", count = 3, pitch = 0.02 }` along `along`, `{ kind = "ring", count = 5, radius = 0.02 }`, `{ kind = "grid", count = [3, 2], pitch = [0.02, 0.015] }` (m). `along` (default x, or y for a nozzle that points along x) also turns a slot |
| `[[nozzle]] path` | in place of `position`, a nozzle that moves: points `[[t, x, y, z], ...]` (s, m) or the name of a file with a line `t, x, y, z` for each, relative to the case; straight lines between the points, at rest before the first and after the last |
| `[[wall]]` | `name`, a `shape`, `solid = "inside"` (a body, default) or `"outside"` (a container), `velocity`, `omega` (rad/s) about `pivot`, `ramp`: time to come up to its speed evenly (s, default 0: at once). With a surface tension: `contact_angle`, the angle at which the free surface meets the wall, through the liquid (degrees, default 90; below 90 the liquid wets the wall), and `contact_hysteresis` (degrees, default 0): an edge that moves to the dry side meets the wall at `contact_angle` + `contact_hysteresis`, one that moves back at `contact_angle` − `contact_hysteresis`, and an edge between the two is held in its place; give some degrees, or a drop wanders |
| `[[wall.part]]` | under a `[[wall]]`: a named part of it, for the shares of its load in `sph_loads.csv`: `name` and a `shape`. A wall particle belongs to the first part whose shape holds it at the start (`outside = true`: to the part when the shape does not hold it); the rest of the wall is the part `rest`. The parts move with the wall. At most 15 for a wall. Without named parts the wall is one part, `all` |
| `[sph.rules]` | switches of the stand-in rules for a switch-off study, each true by default: `passing` (a wall that passes fast does not damp, D606), `holds` (a flat wall that slides fast holds the liquid, D607), `thin` (air gets in where a held layer is thin, D611), `foam` (foam closes, D608). Listing them as true changes no bit |
| `[[refine]]` | fine particles: at a `wall` (its name; the zone moves with it) or in a `shape`, with their `spacing` (at least 1/8 of `[sph] spacing`) up to `distance` (m, default 0) from it. The start is always `packed` |
| `[sph] growth` | growth of the spacing away from a fine zone (m per m, default 0.1) |
| `shape` | `box` (`lower`, `upper`), `sphere` (`center`, `radius`), `cylinder` (`center`, `axis`, `radius`, `length`), `stl` (`file`, `scale`) |
| `[time] end`, `courant` | end of the run (s); (c₀ + v) Δt / h (default 0.6) |
| `[output] particles_every`, `monitor_every` | time between particle files and between rows of `sph.csv` (s) |
| `[output] restart_every` | time between restart files (s); one is written at the end in any case (default 0: only there) |
| `[output] walls` | wall particles in the files too (default true) |
| `[output] loads` | the three tables of what the walls feel, `sph_loads.csv`, `sph_gaps.csv` and `sph_budget.csv`, and their fields in the particle files (default true). The solution is the same bits with and without them |
| `[output] gaps` | the count of the empty spaces, `sph_gaps.csv` and the field `region` (default true) |
| `[output.budget] axis`, `point` | direction and a point of the axis of the angular momentum budget (`sph_budget.csv`); default: axis and pivot of the first wall that turns, else z through the origin |
| `[run] backend` | `cpu` (default), `cuda` (NVIDIA) or `hip` (AMD, never run on one yet); `cpu-kernels` runs the GPU kernels on the CPU threads, for tests |
| `[run] rust_ptx` | the kernel module of `gpu/ptx-kernels/build.py` (default: where it puts it) |

Output: `result.json`, whose `summary` has the steps, the lists, the particles and
the seconds of the run: of the start, the lists and the pair sums (`seconds`) and of
every pass of the steps (`passes`: `moves`, `strain`, `friction`, `films`, `forces`, `density`,
`build`, `sizes`; [recipe 576](../recipes/particles.md#sph-speed)); `sph.csv` with the energies, the extent of the liquid
and the force and torque on every wall (means since the row before), and with nozzles `poured`, `asked` (the integral of the flows) and `left` (what left the domain; kg, in 2D per metre), and with `[energy]` `temperature_min`, `temperature_mean`, `temperature_max` (K) and the heat flows into the liquid `<wall>_heat`, `surface_heat` and `friction_heat` (W, in 2D per metre; means since the row before), and with `[wall.slip]` for every wall `<wall>_wetted` (wetted area, m²), `<wall>_slip_speed` (mean speed of the liquid against the wall, m/s), `<wall>_friction_fx` to `_friction_tz` (the part of the friction in the force and the torque), `<wall>_friction_power` (what the wall gives to the liquid, W) and `<wall>_slip_heat` (W), and `viscous_heat` of the liquid (W; all of the last force sample before the row); `sph/particles_<step>.vtkhdf` with
velocity, pressure, density, volume, `kind` (0 liquid, 1 wall), `body` (the
wall), `surface` (1 at the free surface), `particle_id` and, with several
fluids, `fluid` (0 for `[fluid]`, then the further ones in the order of
their names; the walls have the number after the last) and, with nozzles,
`nozzle` (the nozzle that a particle is still in, from 1 on, or 0) and, with a
flow law, `viscosity` (Pa s) and `shear_rate` (1/s) of the last step and, with
`[energy]`, `temperature` (K); `series.json`;
`restart.sph`, from which the input `restart` of `sph.run` goes on.

What the walls feel (D612, [recipe 671](../recipes/particles.md#sph-wall-loads)), a row
for every row of `sph.csv`:

- `sph_loads.csv`: for every wall, part and face the `area` of its first layer of
  wall particles, the `wetted` share of that area (liquid within one particle
  spacing of the face) and its load in four shares, each as force and as torque about
  the pivot of the wall (`push_fx` .. `push_tz`, `suction_*`, `friction_*`,
  `surface_*`): push, where the liquid presses on the wall, suction, where it pulls
  at it, friction (with `viscous = "implicit"` also that of the implicit step, with `[wall.slip]` that of the sliding), and
  the pull of the surface tension. The shares of all rows of a
  wall add up to its columns in `sph.csv`. The faces of a wall that moves are
  `leading` (the normal into the liquid points along the velocity of the face,
  within 60 degrees), `trailing` (against it) and `sliding`; a wall at rest has the
  face `still`.
- `sph_gaps.csv`: the empty spaces, counted on cells of the finest particles of the
  case (`cell`): `liquid_volume` (that of the particles), `occupied_volume` (the
  cells with liquid: more than the liquid where it has swollen), the number and the
  volume of the regions that are open to the air (`open_regions`, `open_volume`) and
  of those that liquid, or liquid and walls, close off from it (`closed_regions`,
  `closed_volume`, `largest_closed`). A region is open when it reaches the edge of
  the box of the walls; in a closed housing the largest region is the open one.
- `sph_budget.csv`: the `angular_momentum` of the liquid about the axis, its `rate`
  since the row before, the torque of the `walls` on the liquid (summed over every
  step), that of the `weight`, and the `rest`: what neither gave. The rest is zero
  for a liquid that keeps its angular momentum.

The particle files then also hold `wetted` (1 on a wall particle with liquid at its
face), `wall_pressure` (the pressure of the liquid there, Pa) and `region` (1 beside
an open empty space, 2 beside a closed one, 0 elsewhere). The `seconds` of the
summary have `outputs`, the seconds of the rows and the particle files.

<a id="particles-in-a-flow"></a>
## Particles in a flow: `[sph]` of a flow case

A transient volume-of-fluid case (`foehn flow`) with the liquid as its first
phase takes its liquid, or that of a box, as particles:

| Key | Meaning |
|---|---|
| `[sph] case` | the particle case: spacing, walls, model and the liquid at the start in the zone and the layer around it. Density, viscosity and gravity must be those of the flow |
| `[sph] lower`, `upper` | corners of the zone (m); without them all of the liquid is particles. A side inside of the domain is open: liquid goes through it both ways |
| `[sph] forcing` | K of the force that gives the flow the velocity of the particles (default 1) |
| `[sph] blend` | spacings from an open side to where the flow follows the particles alone (default 3) |

The particle files lie in `sph/` beside the fields. Refused (`SPH007`): a
time scheme other than `bdf1`, a step that may be repeated, a restart, MPI
ranks, particles on a GPU or of several sizes, and a zone with an open side
that is full of liquid, without a free surface.
