# Particle cases (`examples/cases/sph/`)

Part of the [Case catalogue](../cases.md): liquids as particles, without a mesh (smoothed particle hydrodynamics, L56, [step 40](../requirements/step40-sph.md)). A particle case is a TOML file of its own, run by the tool `sph.run` (`foehn call sph.run --input <file>.json`, inputs in [`examples/cases/tools/`](tools.md)).

| Case | What it is | Particles | Discussed in |
|---|---|---|---|
| `still_water.toml` | water at rest in a tank (2D): it stays at rest with the hydrostatic pressure | 1 250 | [step 40](../requirements/step40-sph.md) |
| `water_column.toml` | a water column collapses in a tank (2D), Martin & Moyce 1952 | 6 498 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `rotating_cylinders.toml` | oil between a standing and a turning cylinder (2D), exact velocity and torque | 5 884 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `drum_with_bars.toml` | three bars turn in a drum half full of oil (2D) | 4 738 | [gallery 471](../gallery/particles.md#sph-splashing) |
| `drum_with_fine_bars.toml` | the same drum with fine particles that move with the bars | 3 189 | [gallery 497](../gallery/particles.md#sph-fine-zones) |
| `gear_in_oil.toml` | a spur gear turns in an oil bath (3D), churning torque | 42 533 | [gallery 499](../gallery/particles.md#sph-gear) |
| `gear_fzg_wheel.toml` | one gear wheel of a second measured rig churns in oil (3D), loss torque against the measured one | 15 303 | [gallery NNN](../gallery/particles.md#sph-gear-second-rig) |
| `gear_fzg_pair.toml` | the pair of gears of that rig, both scaled to 98 % (3D), loss torque at the shaft of the wheel | 28 134 | [gallery NNN](../gallery/particles.md#sph-gear-second-rig) |
| `disc_in_housing.toml` | a disc turns under water in a closed housing (3D), boundary layers thinner than the particles, measured torque | 3 248 | [gallery 521](../gallery/particles.md#sph-disc) |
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
| `[sph] start` | `lattice` (default, exact for boxes on the lattice) or `packed` (relaxed onto round and STL shapes) |
| `[sph] precision` | pair sums in `f32` (default) or `f64`; the state is always 64-bit |
| `[sph] max_speed` | largest speed expected (m/s); the speed of sound is ten times that. Default: 2 √(g H) of the liquid, or the speed of the walls or of the start |
| `[sph] domain` | `[[x, y, z], [x, y, z]]`: particles outside are removed and counted (`SPH004`); default: the containers |
| `[sph] walls` | `slip` (default), `no-slip`, or `wall-function`: the stress of the power law where the boundary layer is thinner than a particle, that of `no-slip` elsewhere; on a turning wall and under a turning liquid the stress of the turning layer, laminar or turbulent |
| `[sph] turbulence` | `none` (default) or `sigma`, the σ model for the eddies smaller than the particles; needs `viscous = "stress"` |
| `[sph] viscous` | `stress`: from corrected velocity gradients, right torques, 1.7 times the time (default with `no-slip` and `wall-function`); `pairs`: along the pairs (default with `slip`) |
| `[sph] gravity` | m/s² |
| `[fluid] density`, `viscosity` | kg/m³, Pa s |
| `[fluid] pressure` | start pressure of a container that is full (Pa, default 0), high enough that the pressure falls nowhere below 0 |
| `[fluid] tension` | largest tension the liquid bears (Pa); at more it cavitates and the pressure stays there. Default: any tension. Give the pressure of the air, less that of the vapour (9e4), where fast walls tear the liquid; a small value lets the liquid part from a wall as if air came in there |
| `[[fill]]` | a `shape` full of liquid, less the walls, with a start `velocity` and `omega` (rad/s) about `pivot`, a solid rotation |
| `[[wall]]` | `name`, a `shape`, `solid = "inside"` (a body, default) or `"outside"` (a container), `velocity`, `omega` (rad/s) about `pivot`, `ramp`: time to come up to its speed evenly (s, default 0: at once) |
| `[[refine]]` | fine particles: at a `wall` (its name; the zone moves with it) or in a `shape`, with their `spacing` (at least 1/8 of `[sph] spacing`) up to `distance` (m, default 0) from it. The start is always `packed` |
| `[sph] growth` | growth of the spacing away from a fine zone (m per m, default 0.1) |
| `shape` | `box` (`lower`, `upper`), `sphere` (`center`, `radius`), `cylinder` (`center`, `axis`, `radius`, `length`), `stl` (`file`, `scale`) |
| `[time] end`, `courant` | end of the run (s); (c₀ + v) Δt / h (default 0.6) |
| `[output] particles_every`, `monitor_every` | time between particle files and between rows of `sph.csv` (s) |
| `[output] restart_every` | time between restart files (s); one is written at the end in any case (default 0: only there) |
| `[output] walls` | wall particles in the files too (default true) |
| `[run] backend` | `cpu` (default), `cuda` (NVIDIA) or `hip` (AMD, never run on one yet); `cpu-kernels` runs the GPU kernels on the CPU threads, for tests |
| `[run] rust_ptx` | the kernel module of `gpu/ptx-kernels/build.py` (default: where it puts it) |

Output: `result.json`; `sph.csv` with the energies, the extent of the liquid
and the force and torque on every wall (means since the row before); `sph/particles_<step>.vtkhdf` with
velocity, pressure, density, volume, `kind` (0 liquid, 1 wall), `body` (the
wall), `surface` (1 at the free surface) and `particle_id`; `series.json`;
`restart.sph`, from which the input `restart` of `sph.run` goes on.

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
