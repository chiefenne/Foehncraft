# Particles without a mesh

Part of the [Recipes](../recipes.md): liquids as particles (smoothed particle hydrodynamics, L56, crate `foehncraft-sph`). A particle case is its own TOML file ([keys](../cases/sph.md#particle-case-file-keys)), run through the tool registry.

| # | Recipe |
|---|---|
| 471 | [Run a liquid as particles](#sph-run) |
| 497 | [Put fine particles where they are needed](#sph-refine) |
| 499a | [Get the churning torque of a gear](#sph-gear) |
| 499b | [Put particles into a finite-volume flow](#sph-in-a-flow) |
| 553 | [Check a wheel and a pair of gears against a second measured rig](#sph-gear-second-rig) |
| 521 | [Get the friction of a turning wall](#sph-disc) |
| 556 | [Put air or a second liquid into a particle run](#sph-two-fluids) |
| 571 | [Give a liquid its surface tension and a wall its contact angle](#sph-surface-tension) |
| 576 | [See where the time of a particle run goes, and keep its numbers when you make it faster](#sph-speed) |
| 580 | [Keep the waves in a full tank of two fluids: a reference density and a shaken start](#sph-reference-density) |
| 596 | [Give a liquid its surface tension against a gas](#sph-gas-surface) |
| 666 | [Pour a liquid out of nozzles](#sph-nozzles) |
| 670 | [Pour a liquid onto a surface with both solvers](#pour-both-solvers) |
| 671 | [See what a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum](#sph-wall-loads) |
| 672 | [Give particles a flow law: pastes, and liquids that thin](#sph-flow-laws) |
| 674 | [Give particles a temperature: a cold plate, air, friction](#sph-temperature) |
| 687 | [Let a thick liquid slide along a wall](#sph-wall-slip) |
| 679 | [Pour honey or cement paste onto a surface of your own](#pour-honey-paste) |
| 695 | [Choose the settings of a particle run for a film](#particle-film) |

---

<a id="sph-run"></a>
## 471. Run a liquid as particles

1. Write the case: the spacing, the liquid, the shapes it fills and the
   walls. No mesh is needed.

   ```toml
   case_format = "sph-0.2"

   [sph]
   dimension = 2
   spacing = 0.0015
   start = "packed"          # follow round walls
   walls = "no-slip"
   gravity = [0.0, -9.81, 0.0]
   max_speed = 2.0           # the largest speed you expect

   [fluid]
   density = 870.0
   viscosity = 0.03

   [[fill]]
   shape = "box"
   lower = [-0.1, -0.1, 0.0]
   upper = [0.1, -0.02, 0.0]

   [[wall]]
   name = "drum"
   shape = "cylinder"
   solid = "outside"         # the liquid is inside of it
   center = [0.0, 0.0, 0.0]
   radius = 0.1

   [[wall]]
   name = "bar"
   shape = "cylinder"
   center = [0.0, 0.06, 0.0]
   radius = 0.013
   omega = [0.0, 0.0, 12.0]  # turns about pivot (default: the origin)

   [time]
   end = 1.0

   [output]
   particles_every = 0.05
   ```

2. Look at the start alone, then run it:

   ```sh
   cargo build --release -p foehncraft-cli
   target/release/foehn call sph.fill --input examples/cases/tools/sph_drum_with_bars.json
   target/release/foehn call sph.run --input examples/cases/tools/sph_drum_with_bars.json
   ```

3. Read `sph.csv` (force and torque of every wall over time) and open
   `series.json` in MurmelCraft or the `.vtkhdf` files in ParaView
   (colour by `velocity`, hide `kind` = 1).

A stopped run (Ctrl-C ends it after the step, with its files) or one that
should go on longer continues from its `restart.sph`, with the same numbers
as a run that never stopped. Raise `time.end` if it was reached, and give
the file in the input of `sph.run`; into the same folder `sph.csv` and
`series.json` go on:

```json
{"case": "drum.toml", "out": "output/drum", "restart": "output/drum/restart.sph"}
```

For long runs write it more often with `[output] restart_every` (s). The
backend may change between the parts; then the numbers agree to rounding.

Choose the spacing so that a gap or a jet you care about holds at least ten
particles; half the spacing costs 8 times the time in 2D and 16 times in
3D. A run that stops with `SPH003` met a speed above the expected one:
raise `max_speed` (the step shrinks with it).

On a GPU: build with `--features cuda` (or `hip`) and the kernels with
`python3 gpu/ptx-kernels/build.py` (`--amd`), then add to the case:

```toml
[run]
backend = "cuda"
```

`python3 tools/check/sph_gpu.py` builds both and compares the GPU with the
CPU, with a table of the speeds. Without a GPU of your own, open
[`tools/notebooks/sph_gpu_colab.ipynb` in Google Colab](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/sph_gpu_colab.ipynb),
choose a T4 runtime and run all cells.

Check everything on this machine with one command:

```sh
python3 tools/check/sph.py
```

---

<a id="sph-refine"></a>
## 497. Put fine particles where they are needed

`[sph] spacing` is the coarsest spacing. Name the walls or give the shapes
where the particles shall be finer:

```toml
[sph]
dimension = 2
spacing = 0.0024
growth = 0.1              # the spacing grows by a tenth of the distance

[[refine]]
wall = "bar1"             # the zone moves with this wall
spacing = 0.0008
distance = 0.002          # as fine up to 2 mm from the wall

[[refine]]
shape = "box"             # a zone that stays
lower = [0.0, 0.0, 0.0]
upper = [0.3, 0.2, 0.0]
spacing = 0.0012
```

1. Give a zone that covers the smallest gap or boundary layer you care for,
   and look at the start with `sph.fill`.
2. Run it: the last lines name the particles that split and the pairs that
   merged; `volume` in the particle files shows the sizes.

The finest spacing sets the time step of all particles, so a run saves the
particles, not the steps. That pays when the fine zone is a small part of
the liquid, above all in 3D. A finest spacing below an eighth of the
coarsest is refused.

```sh
target/release/foehn call sph.run --input examples/cases/tools/sph_drum_with_fine_bars.json
```

---

<a id="sph-gear"></a>
## 499a. Get the churning torque of a gear

Take the gear as an STL file; `tools/mesh/spur_gear_stl.py` writes a spur gear
with involute flanks:

```sh
python3 -m tools.mesh.spur_gear_stl gear.stl --module 3 --teeth 53 --width 24
```

```toml
[sph]
dimension = 3
spacing = 0.004
walls = "wall-function"   # the boundary layer is thinner than a particle
turbulence = "sigma"

[fluid]
density = 885.0
viscosity = 0.0398
tension = 9.0e4           # Pa; at more the oil cavitates

[[wall]]
name = "gear"
shape = "surface"
file = "gear.stl"         # STL in mm, STEP or a surface file of MurmelCraft
omega = [0.0, 0.0, 104.72]
ramp = 0.03               # comes up to its speed in half a turn

[[refine]]
wall = "gear"
spacing = 0.002
distance = 0.001
```

1. Give the wall a `ramp` of about half a turn: a gear that jumps to its
   speed tears the oil. The `tension` is the pressure of the
   air: a smaller one lets the oil part from the teeth sooner.
2. The finest particles must fit between two teeth, at least three across.
3. The torque is `gear_tz` in `sph.csv`, the mean since the row before. Leave
   out the first turn and take the mean of whole turns.
4. Do not take the number for the loss of a gearbox: with 1 mm the
   torque is 39 % below the fit of measured ones at 1000 rpm and 24 % above it
   at 3000 rpm
   ([gallery 499a](../gallery/particles.md#sph-gear)).

```sh
target/release/foehn call sph.run --input examples/cases/tools/sph_gear_in_oil.json
```

---

<a id="sph-in-a-flow"></a>
## 499b. Put particles into a finite-volume flow

Start from a volume-of-fluid case that runs, with the liquid as the first
phase, and write a particle case with the same density, viscosity and gravity
([keys](../cases/sph.md#particles-in-a-flow)). Then add to the flow case:

```toml
[sph]
case = "../sph/drop_into_pool.toml"
lower = [0.0, 0.12, 0.0]  # the zone; without the corners all liquid is particles
upper = [0.6, 0.8, 0.01]

[time]
scheme = "bdf1"
```

1. Take particles of half the size of a cell, or of its size at most.
2. The walls of the particle case are those of the flow. Its `[[fill]]` holds
   the liquid of the zone and of the layer around it at the start, the same as
   the `[[vof.region]]` of the flow.
3. A side of the zone lies on the edge of the mesh, or at least 4.4 spacings
   (2D) inside: there the layer of particles that the flow leads has its place.
   Such a side is open, and liquid goes through it both ways.
4. Lay open sides where the liquid passes, or well below a splash. In calm
   water they stir it slowly.
5. `sph/` beside the fields holds the particles; the log tells how many came in
   and went out.

```sh
target/release/foehn flow examples/cases/flow/sph_drop_into_pool.toml --out output/sph_drop_into_pool
```

---

<a id="sph-gear-check"></a>
## 501. Check the torque of a gear against a measured one, on a GPU

The gear case of the catalogue, `examples/cases/sph/gear_in_oil.toml`, is a
measured rig (Changenet & Velex 2008: housing 380 x 260 x 100 mm, module
3 mm, 53 teeth, 24 mm wide, oil up to half the pitch radius). One command
runs it with particles of 2, 1 and 0.5 mm at the teeth, at 1000 rpm for 1 s
and at 3000 rpm for 0.5 s, and compares the torque with the fit of the
measured ones:

```sh
python3 tools/check/sph_gear.py                # NVIDIA GPU; --backend hip for AMD
python3 tools/check/sph_gear.py --sizes 2,1    # the two coarse sizes only
```

1. The runs are long: the two with 0.5 mm take hours on a GPU. While a run
   is at work, a line shows its time and what is left of it.
2. Stop the command with Ctrl-C when the machine is needed: the run ends its
   step and writes its restart file. Call the same command again and it goes
   on from there; finished runs are kept. `--fresh` starts all of them again.
3. Every run prints its particles, its torque (the mean of the last quarter
   of the run), how far that is from the quarter before, and its speed. The
   check passes when the finest size lies within 15 % of the fit at both
   speeds and the two finest sizes within 10 % of each other. **It does not
   pass as a whole today**: with 1 mm the torque is 39 % low at 1000 rpm and
   24 % high at 3000 rpm
   ([gallery 499a](../gallery/particles.md#sph-gear)), so do not take the loss
   of a fast gearbox from these runs.
4. The pictures are in `target/sph-gear/`: the oil and the teeth of the
   finest runs, and `torques.png` with the torque of every run over the
   time. Make them again with `python3 -m tools.plot.sph rig OUT.png RUN`
   and `python3 -m tools.plot.sph sizes OUT.png target/sph-gear`.
5. For a gear of your own, copy the case, put in your STL file, housing, oil
   and speed, and keep `[[refine]] distance` at about half the gap between
   two teeth, so that the whole gap has the fine size. Ten particles between
   two teeth is the practice of published work with this method; with two or
   three the teeth run empty.
6. Without a GPU, `--backend cpu --sizes 2 --trial 0.01` shows in some
   minutes that the case runs; it does not judge the torque.
<a id="sph-gear-second-rig"></a>
## 553. Check a wheel and a pair of gears against a second measured rig

The cases `examples/cases/sph/gear_fzg_wheel.toml` and `gear_fzg_pair.toml`
are the no-load loss rig of the FZG in Munich with its type C gears, as
H. Liu measured it (TU München 2025,
<https://mediatum.ub.tum.de/doc/1772121/document.pdf>): a wheel of 24 teeth
and the pair with its pinion of 16 teeth (module 4.5 mm, 14 mm wide) in a
housing of 268 x 180 x 56 mm, in oil that stands 3 modules above the lowest
tooth tip. One command runs the wheel at 10, 20, 30 and 40 m/s at the pitch
circle and the pair at 10, 20 and 30 m/s, with particles of 1 mm at the
teeth, and compares the loss torque with the measured churning torque:

```sh
python3 tools/check/sph_gear_fzg.py                # NVIDIA GPU; --backend hip for AMD
python3 tools/check/sph_gear_fzg.py --only wheel   # the single wheel only (or: --only pair)
python3 tools/check/sph_gear_fzg.py --speeds 10,20 # these speeds only
```

1. Every run takes its gears up to the speed at 40 m/s² at the pitch circle
   (0.25 s for 10 m/s, 1 s for 40 m/s) and goes on for 0.345 s, as the runs
   of the thesis. The mean loss torque of these 0.345 s is the torque of the
   run. It passes within 0.1 N m of the measured torque, the stated accuracy
   of the torque sensor of the rig, and the torque must rise from each speed
   to the next.
   **It does not pass today**: the torque is too high, by up to 0.41 N m
   ([gallery 553](../gallery/particles.md#sph-gear-second-rig)), so do not
   take the losses of gears from these runs.
2. The runs are long, on an RTX 2080 up to 50 minutes each with `--size 2`
   and 1.5 hours for the wheel at 20 m/s with 1 mm, since the time step falls
   with the speed. Stop the command with Ctrl-C when the machine is
   needed and call it again: it goes on from the restart files, and finished
   runs are kept. `--fresh` starts all of them again.
3. The loss torque of the pair is taken at the shaft of the wheel: the power
   that both gears lose over the speed of the wheel, `-gear_tz + 1.5
   pinion_tz` of the monitor file (the pinion turns 1.5 times as fast, the
   other way round).
4. The pictures are in `target/sph-gear-fzg/`: the oil, the teeth close up
   and the loss torque over the time with the measured one. Make one again
   with `python3 -m tools.plot.sph fzg OUT.png RUN`.
5. For a pair of your own gears, write both with
   `tools/mesh/spur_gear_stl.py`: `--shift` and `--tip-diameter` for gears
   with a profile shift, `--centre X Y` for the axis of the second gear,
   `--turn` by half a pitch (180 degrees over its number of teeth) so that
   its gap meets a tooth of the first one, and `--shrink 0.98` for both.
   Without the shrinking the flanks touch, and no particle fits between
   them. Give the second gear its `pivot` and the speed of the first one
   times the ratio of the teeth, with the other sign.
6. Without a GPU, `--backend cpu --size 2 --only wheel --speeds 10` runs the
   wheel with coarse particles in about 40 minutes on four cores;
   `--trial 0.01` only shows that the cases run.

<a id="sph-disc"></a>
## 521. Get the friction of a turning wall

A disc, the end of a gear or a drum turns fast in a liquid, and its boundary
layer is thinner than any particle you can afford. The wall function gives
the stress of that layer:

```toml
[sph]
dimension = 3
spacing = 0.00625
walls = "wall-function"   # the stress of the layer on a turning wall
turbulence = "sigma"
shifting = false          # in a full container: shifting brakes a turning liquid

[fluid]
density = 1000.0
viscosity = 1.0e-3
pressure = 1.0e5          # a full container: above the suction at the axis

[[wall]]
name = "rotor"
shape = "cylinder"
solid = "inside"
center = [0.0, 0.0, -0.025]
axis = [0.0, 0.0, 1.0]
radius = 0.125
length = 0.05
omega = [0.0, 0.0, 100.0]
```

1. Nothing else is to set: the law reads the rate of the wall from its
   `omega` and the rate of the liquid from the velocities of the particles.
   On walls and under liquids that do not turn it is the law of the flat
   plate.
2. Three or four particles across a gap are enough for the torque. They do
   not show the thin flow along the walls (out on the disc, back on the
   lid).
3. Let a disc reach under the wall around it, as `radius = 0.125` does under
   the shroud of 0.1 m: then the liquid at the rim has all of the face of
   the disc below it.
4. The torque is `rotor_tz` in `sph.csv`, the mean since the row before.
   For the moment coefficient of the two sides of a disc divide the torque
   of one side by ρ ω² a⁵/4.
5. A closed housing comes into balance slowly, in about 40 turns from rest.
   Start the liquid with the swirl you expect (`omega` of the `[[fill]]`,
   0.4 of the disc's rate for a turbulent layer) and check that the torque
   of the housing equals that of the disc.
6. On a disc in a liquid at rest with a local Reynolds number ω r²/ν between
   3.5 · 10⁴ and 2.6 · 10⁵ the law is turbulent where the real layer is
   still laminar: up to 1.6 times the stress
   ([gallery 521](../gallery/particles.md#sph-disc)).

```sh
target/release/foehn call sph.run --input examples/cases/tools/sph_disc_in_housing.json
python3 tools/check/sph_disc.py
```

---

<a id="sph-two-fluids"></a>
## 556. Put air or a second liquid into a particle run

Without it, the space around the liquid of a particle run is empty. Name a
further fluid and fill it in, and the liquid moves under air, or under
another liquid:

```toml
[sph]
dimension = 2
spacing = 0.01
gravity = [0.0, -9.81, 0.0]

[fluid]                 # the first fluid, as before
density = 1000.0
viscosity = 1.0e-3

[fluids.air]            # a further fluid; any name
density = 1.2
viscosity = 1.8e-5

[[fill]]                # the air fills all of the tank
shape = "box"
lower = [0.0, 0.0, 0.0]
upper = [0.5, 0.5, 0.0]
fluid = "air"

[[fill]]                # the water takes the lower half out of it
shape = "box"
lower = [0.0, 0.0, 0.0]
upper = [0.5, 0.25, 0.0]

[[wall]]
name = "tank"
shape = "box"
solid = "outside"
lower = [0.0, 0.0, 0.0]
upper = [0.5, 0.5, 0.0]
```

1. A `[[fill]]` without `fluid` holds the fluid of `[fluid]`. Where two
   fills overlap, the later one holds its fluid: fill the whole container
   with the light fluid first, then the liquid into it.
2. Close the container: the checks have closed ones, a gas with an open
   side is not tried.
3. All fluids have the speed of sound of the run, ten times `max_speed`, so
   air costs no smaller time step, only its particles: 219 000 instead of
   72 000 in the gear case.
4. Keep a gas on top. Its pressure must stay below about a tenth of its
   density times the square of the speed of sound, which is 10 times its
   own density times `max_speed`²: air under 0.5 m of water needs
   `max_speed = 20` instead of 4.4. A start pressure (`fluid.pressure`) is
   not for runs with a gas.
5. A gas, which is a fluid lighter than a tenth of the heaviest, bears no
   tension: stretched, it leaves a gap. `tension` under `[fluids.<name>]`
   gives it one.
6. The particle files carry the field `fluid` (0 for `[fluid]`, then the
   further ones by name), and the density of each particle is that of its
   fluid. The loads of the walls in `sph.csv` are those of all fluids.
7. Two fluids of similar weight cost the waves between them height (28 % in
   a period under a gas a fifth as heavy as the water). For water under a
   heavy gas, take the particles inside a finite-volume flow
   ([recipe 499b](#sph-in-a-flow)).
8. Where a body shuts air in against the liquid, as the teeth of a gear do
   when they enter the oil, the air breaks out at many times the speed of
   the body. Look at the column `max_speed` of `sph.csv`: a particle that
   reaches the speed of sound of the run stops it (`SPH003`), and a larger
   `max_speed` in the case raises the speed of the air with it.

```sh
target/release/foehn call sph.run --input examples/cases/tools/sph_two_layers.json
python3 -m tools.plot.sph layers layers.png output/sph_two_layers
python3 tools/check/sph_fluids.py
# the gear in oil and air against the gear in oil alone, two turns
python3 tools/check/sph_fluids.py --gear 0.135
python3 -m tools.plot.sph air gear.png target/sph-gear/cpu-2mm-1000rpm-0.135s-air target/sph-gear/cpu-2mm-1000rpm-0.135s
```

([gallery 556](../gallery/particles.md#sph-two-fluids))

---

<a id="sph-surface-tension"></a>
## 571. Give a liquid its surface tension and a wall its contact angle

Drops, films and edges of a liquid at the scale of millimetres are shaped
by the surface tension. One key turns it on, two more say how the liquid
meets a wall:

```toml
[sph]
dimension = 2
spacing = 5.0e-5
start = "packed"

[fluid]
density = 1000.0
viscosity = 0.05
surface_tension = 0.072      # N/m, against the gas beyond the free surface

[[wall]]
name = "floor"
shape = "box"
lower = [-0.0035, -0.0012, 0.0]
upper = [0.0035, 0.0, 0.0]
contact_angle = 120          # degrees, through the liquid
contact_hysteresis = 5       # degrees

[[fill]]
shape = "cylinder"
center = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
radius = 0.001
```

1. Take `start = "packed"`. On a lattice a round surface is a stair, whose
   curvature is noise.
2. Size the particles on the smallest radius of curvature that matters: 20
   particles over the radius of a drop give its period within 4 % and its
   angle on a wall within 3°, 40 give the period within 1 %. In 3D, 10 over
   the radius give 6 %, 32 give 2.5 %.
3. The run sets its speed of sound from the surface tension, at least ten
   times √(γ/(ρ Δx)), and its time step from the shortest capillary wave.
   Fine particles are costly here: half the spacing takes 2.8 times the
   steps.
4. `contact_angle` is the angle between the wall and the free surface,
   through the liquid: 0 to 90 for a wall that the liquid wets, 90 to 180
   for one that it does not. Without the key it is 90. Angles from 15 to
   165 degrees are taken as they are.
5. Give a `contact_hysteresis` of some degrees. The edge then moves forward
   only above `contact_angle` + `contact_hysteresis` and back only below
   `contact_angle` − `contact_hysteresis`, as on a real wall, and a drop
   stays in its place. With 0 a drop wanders along the wall after 0.1 s.
6. A drop on a wall needs viscosity: keep μ/√(ρ γ Δx) at 0.2 or more. With
   water and 50 µm it is 0.017, and the edge of the drop breaks up; the
   case has 0.05 Pa s, as a mixture of glycerol and water. A free drop of
   water is fine.
7. A free drop in no gravity wanders slowly, some mm/s after 40 ms, as the
   forces of its surface add up to zero only within about 1 %. Read its
   period from the first two swings. Gravity, or a wall, holds it.
8. `stretch` of a `[[fill]]` gives the liquid rates of strain along x, y and
   z at the start (1/s, about `pivot`; they add up to zero): a drop then
   swings. The exact period of a small swing is 2π/ω with ω² = 6 γ/(ρ R³)
   for a disc and 8 γ/(ρ R³) for a ball.
9. The surface tension goes with one liquid: not with `[fluids]`, and not
   with particles inside a finite-volume flow. A surface that is hollow as
   seen from the liquid (a meniscus in a tube) is not formed.
10. The loads in `sph.csv` hold the pull of the surface on the wall at the
    edge of a drop, to within 0.3 of that pull: enough for the loads of a
    flow, too coarse to weigh a drop of a millimetre.

```sh
target/release/foehn call sph.run --input examples/cases/tools/sph_drop_on_wall.json
python3 -m tools.plot.sph wetting wall.png 120=output/sph_drop_on_wall
target/release/foehn call sph.run --input examples/cases/tools/sph_drop_swings.json
python3 -m tools.plot.sph swing swing.png output/sph_drop_swings
python3 tools/check/sph_tension.py
```

([gallery 571](../gallery/particles.md#sph-surface-tension))

<a id="sph-speed"></a>
## 576. See where the time of a particle run goes, and keep its numbers when you make it faster

A long run with fine particles at a body, such as the gear of
[recipe 501](#sph-gear-check), is worth a look at its clock before it is
started for hours.

1. Run a short piece of the case and read the last lines of `sph.run`:

   ```
   time of the steps: velocity slopes 33 %, forces 30 %, densities 20 %, moves 2 %, lists 15 %, split and merge 1 %
   ```

   The same numbers, in seconds, are in `result.json` under `summary` →
   `passes`, beside `seconds` (the start, the lists, the pair sums, the
   rest). On a GPU a pass is timed in one step of 16, after a wait for the
   device, and scaled up: the shares are estimates there.
2. What the passes are. `strain`, the velocity slopes: only with a viscous
   stress, a wall function or the eddy viscosity. `films`: the surface
   tension. `forces`: the pressure and viscous forces, and every fourth
   step the loads on the walls with them. `density`: the continuity
   equation, the shifting and the largest speed of the step. `moves`: the
   half steps and the walls that move. `build`: sorting the particles and
   searching the neighbour lists, every few steps. `sizes`: splitting and
   merging particles of a `[[refine]]`, on the host also in a GPU run.
3. A new list comes when a particle or a wall has moved 0.2 of the
   smoothing length of the finest particles. A fast wall therefore sets
   the pace of the lists, not the liquid: the gear at 1000 rpm takes a new
   list every four to five steps at any size of the particles.
4. Finer particles at a body cost more than their number: the time step
   falls with their size, for all particles. With `[[refine]]` at half the
   size, a run takes about twice the steps and several times the particles
   at the body. A time step of its own for every size is not built; on the
   gear most particles are of the finest size, so it could save a quarter
   of the work at best ([step 40](../requirements/step40-sph.md#findings-of-s10)).
5. To see what a change of the code did, run the solver before and after
   it on the same machine:

   ```sh
   python3 tools/check/sph_speed.py --before REF                # NVIDIA GPU
   python3 tools/check/sph_speed.py --before REF --backend cpu  # the CPU threads
   ```

   REF is the commit before the change (a branch, a tag, or
   `<merge commit>~1` for a merged change). The command builds that commit
   in a worktree below `target/` with its own build folder, runs the first
   steps of the gear with 1 mm at the teeth with both, and passes when the
   monitor file and the restart file are the same byte by byte and the
   steps took less time: 40 minutes on four cores, 25 of them the two
   builds. `--size 2` runs a quarter of the particles; `--end` sets the
   length of the runs. On a machine with several GPUs select the
   card first: `CUDA_VISIBLE_DEVICES=GPU-...` (`nvidia-smi -L`).
6. Compare bytes, not digits. In a run whose particles split and merge, a
   change in the last bit of one number grows to half a percent of the
   kinetic energy within some hundred steps. A change that is meant to
   keep the results keeps every bit, or it is a change of the results and
   is checked on means over turns, as the torque of
   [recipe 501](#sph-gear-check).
7. Time two fresh builds back to back, without a profiler attached. A
   machine in the cloud wanders by a tenth between two runs.

**Limits.** The lists gain only with particles of several sizes whose
spacings differ by more than 2.2 times (two or more bins in a search
cell); with 2 mm at the teeth of the gear, 4 mm far from it, they are
searched as before. The start of a run, with the packing of the particles,
is not faster and is repeated when a run goes on from a restart file:
4.5 minutes with 1 mm at the teeth on four cores. No GPU has run the check
yet.

([gallery 576](../gallery/particles.md#sph-speed))

<a id="sph-reference-density"></a>
## 580. Keep the waves in a full tank of two fluids: a reference density and a shaken start

A closed tank holds a liquid under a second fluid that is not much
lighter: a liquid under a gas at high pressure, water under oil. As
particles ([recipe 556](#sph-two-fluids)) its waves die sooner than they
should: under a gas a fifth as heavy as the water a wave lost 28 % of its
height in one period.

1. Check that the container is full: every place between the walls holds a
   particle of one of the fluids, and there is no free surface. A reference
   density is refused otherwise.
2. Give the density of the lightest fluid as the reference, and a start
   pressure:

   ```toml
   [sph]
   reference_density = 200.0   # kg/m3, the lightest fluid

   [fluid]
   pressure = 100.0            # Pa, the pressure at the highest point at the start
   ```

   The pressure of the particles then counts from the weight of that
   fluid. The lightest fluid has no weight left, and the others have what
   they weigh more. Where two fluids slide along each other they do so
   under the start pressure, not under the weight of what lies above, and
   lose less of their motion.
3. The start pressure keeps the lightest fluid from coming under tension,
   which tears it. 50 to 100 Pa are enough for a wave of some centimetres;
   more costs height again (300 Pa: three points of 84). A gas (a fluid
   lighter than a tenth of the heaviest) bears no tension and needs none:
   under air give `reference_density = 1.2` alone.
4. Start without rows: `start = "shaken"` in `[sph]`. Every particle is
   moved off the lattice by up to a fifth of its spacing, the same way in
   every run, and the particles are packed then. Use it when the first
   moments count, as for the height of a wave after one period; the
   particles of a lattice start lose their rows in the first shear, at the
   cost of some of the motion. `start = "packed"` alone leaves a full box
   on its lattice.
5. Read the results as before. The particle files hold the whole pressure
   (that of the particles, the weight of the reference and the start
   pressure), and the loads on the walls hold the whole weight. To compare
   the pressure with a hydrostatic one, add the start pressure.
6. Run the check of the two keys:

   ```sh
   python3 tools/check/sph_reference.py                  # the CPU threads
   python3 tools/check/sph_reference.py --backend cuda   # an NVIDIA GPU, and against the CPU
   python3 tools/check/sph_reference.py --only sloshing
   ```

   It runs fluids at rest (pressure within 2 % of that at the bottom,
   weight on the tank within 3 %) and the wave under the heavy gas (period
   within 3 % of the linear theory, at least 85 % of the height after one
   period), and prints the wave without the keys and with the reference
   density alone beside it: 72.5 %, 84.2 % and 87.6 %.

**Limits.** Not with a free surface, a surface tension or inside a
finite-volume flow. A reference density between 0 and that of the lightest
fluid helps in part (half of it: 79 % where the whole gives 84 %). The
waves still lose height, 8 % in the first half period and 4 % in each
later one under the heavy gas. The weight of the reference comes onto the
walls through the pair sums, within 0.5 % in 2D with 50 particles on the
width and 1.6 % in a cube with 20. Not checked with `[[refine]]`; no GPU
has run it yet.

([gallery 580](../gallery/particles.md#sph-reference-density))

<a id="sph-gas-surface"></a>
## 596. Give a liquid its surface tension against a gas

Water and air both as particles ([recipe 556](#sph-two-fluids)), with the
surface tension between them and the contact angle of the walls: a drop in
air, a drop on a wall, a meniscus in a tube.

1. Give the gas as a further fluid and fill it around the liquid; the later
   fill holds where two overlap:

   ```toml
   [fluid]
   surface_tension = 0.072     # N/m, against the gas

   [fluids.air]
   density = 1.2
   viscosity = 1.8e-5

   [[fill]]
   shape = "box"               # air everywhere in the tank
   lower = [-0.003, 0.0, 0.0]
   upper = [0.003, 0.0025, 0.0]
   fluid = "air"

   [[fill]]
   shape = "cylinder"          # the water in it
   center = [0.0, 0.0, 0.0]
   axis = [0.0, 0.0, 1.0]
   radius = 0.001
   ```

2. Resolve the curve: 20 particles over the radius of a drop give its
   pressure within 6 %, 40 within 2 %.
3. A wall takes `contact_angle` (degrees, through the liquid; below 90 the
   liquid wets it), and `contact_hysteresis` for an edge that shall stick.
4. A closed container with a wall that the liquid wets: give a start
   pressure (`[fluid] pressure = 100.0`) and a speed of sound that keeps
   the air nearly incompressible (`[sph] max_speed = 4.0`). Without them
   the liquid under tension drifts and gets voids.
5. Read the pressure of the particle files over that of the air far from
   the surface: that is the jump of Laplace. In a channel of width W it is
   2 σ cos θ / W.
6. Run the check:

   ```sh
   python3 tools/check/sph_gas_surface.py                  # the CPU threads
   python3 tools/check/sph_gas_surface.py --backend cuda   # an NVIDIA GPU, and against the CPU
   python3 tools/check/sph_gas_surface.py --only drop
   ```

**Limits.** 2D only is checked, water and air. Contact angles from 45 to 120
degrees: a drop asked for 135 degrees takes 122, and in earlier trials a
wall wetted by 30 degrees let a film climb it. The swinging drop damps about four times as fast as the
viscosity of water alone. Not inside a finite-volume flow, and no GPU has
run it yet.

([gallery 596](../gallery/particles.md#sph-gas-surface))

---

<a id="sph-nozzles"></a>
## 666. Pour a liquid out of nozzles

1. Give the case a free surface, gravity and a domain that holds the nozzle,
   its plug and the surface below. Liquid that leaves the domain is gone and
   counted, so a jet may fall out of the bottom.

   ```toml
   [[nozzle]]
   name = "arm"
   diameter = 0.01             # m; or shape = "slot" with length and width
   position = [0.0, 0.0, 0.04] # the centre of the opening
   flow = 0.03                 # kg/s
   ```

2. Let the flow start and stop softly with a table in place of the number:
   `flow = [[0.0, 0.0], [0.05, 0.03], [1.75, 0.03], [1.8, 0.0]]` (s, kg/s).
3. Several equal nozzles are one entry. The `flow` is that of each of them:
   `array = { kind = "row", count = 3, pitch = 0.025 }`, or `kind = "ring"`
   with `count` and `radius`, or `kind = "grid"` with two counts and pitches.
   `along` turns the row, and a slot with it.
4. Move the nozzle with `path` in place of `position`: points
   `[[t, x, y, z], ...]` or the name of a file with such lines.
5. Resolve the opening with at least eight particles across. A thick liquid
   takes `viscous = "implicit"` in `[sph]`: without it the step falls with
   Δx² ρ / μ.
6. Compare `poured`, `asked` and `left` in `sph.csv`: poured and asked differ
   by less than one layer of particles.
7. Draw the run and check the solver:

   ```sh
   python3 -m tools.plot.sph pour pour.png output/sph_pour_row_on_plate
   python3 tools/check/sph_nozzles.py                  # the CPU threads
   python3 tools/check/sph_nozzles.py --backend cuda   # an NVIDIA GPU, and against the CPU
   ```

**Limits.** At most 16 entries. Not with `[[refine]]`, a start pressure or a
reference density, and not inside a finite-volume flow. Flow laws with a
yield stress, as concrete has: [recipe 672](#sph-flow-laws). No GPU has run the nozzles yet.

([gallery 666](../gallery/particles.md#sph-nozzles))

---

<a id="sph-wall-loads"></a>
## 671. See what a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum

`sph.csv` gives one force and one torque for a wall. When that torque is off,
three more tables say where it comes from (D612,
[gallery 671](../gallery/particles.md#sph-wall-loads)). Every run with walls
writes them, a row for every row of `sph.csv`; they change no bit of the run.

1. Run the case as it is and plot the wall that interests you:

   ```sh
   target/release/foehn call sph.run --input examples/cases/tools/sph_drum_with_bars.json
   python3 -m tools.plot.sph loads bar.png output/sph_drum_with_bars bar1
   ```

   The picture shows the pressure of the liquid and of the wet faces of the
   walls, the torque of the wall in its shares over time, and the wetted
   share of its faces. Without a name it takes the moving wall with the
   largest load.
2. Read `sph_loads.csv`. For every wall, part and face it has the `area`, the
   `wetted` share of that area, and four shares of the load, each as force and
   as torque about the pivot of the wall: `push_*` (the liquid presses on the
   wall), `suction_*` (it pulls at it), `friction_*` and `surface_*` (the pull
   of the surface tension). All rows of a wall at a step add up to its columns
   in `sph.csv`.
3. The faces come by themselves. A wall at rest has one face, `still`. On a
   wall that moves, a face is `leading` where its normal into the liquid points
   along its own velocity (within 60 degrees), `trailing` where it points
   against it, and `sliding` in between. A bar that is pushed through a
   liquid shows push on the leading faces; what it shows on the trailing
   faces is the question of the air pressure
   ([step 40](../requirements/step40-sph.md#plan-of-s13-to-s16)).
4. Name further parts by shapes, under the wall they belong to:

   ```toml
   [[wall]]
   name = "tank"
   shape = "box"
   solid = "outside"
   lower = [0.0, 0.0, 0.0]
   upper = [1.0, 1.0, 0.0]

   [[wall.part]]
   name = "floor"
   shape = "box"
   lower = [-1.0, -1.0, 0.0]
   upper = [2.0, 0.0, 0.0]
   ```

   A wall particle belongs to the first part whose shape holds it at the
   start (`outside = true` turns a shape around), the rest of the wall to the
   part `rest`. The parts move with the wall; up to 15 for a wall. For a
   gear, a cylinder about the axis up to the root circle with `outside = true`
   names the teeth, and the leading and trailing faces of that part are the
   two flanks.
5. Read `sph_gaps.csv` for the air. The run counts the empty spaces on cells
   of its finest particles: the regions that reach the edge of the box of the
   walls are open to the air (in a closed housing: the largest one), the
   others are closed off by liquid, or by liquid and walls. `closed_volume` and
   `largest_closed` are the pockets behind a body; `occupied_volume` less
   `liquid_volume` is the room between the particles of a liquid that has
   swollen. A gap counts from about two particle spacings. In the particle
   files `region` is 2 on the particles beside a closed space:

   ```sh
   target/release/foehn call sph.run --input examples/cases/tools/sph_sealed_air_space.json
   python3 -m tools.plot.sph spaces spaces.png output/sph_sealed_air_space
   ```
6. Read `sph_budget.csv` for the angular momentum of the liquid about an
   axis: its `rate`, the torque of the `walls` on the liquid, that of the
   `weight`, and the `rest`. The axis is that of the first wall that turns;
   set another with

   ```toml
   [output.budget]
   axis = [0.0, 0.0, 1.0]
   point = [0.0, 0.0, 0.0]
   ```

   and plot it with `python3 -m tools.plot.sph budget budget.png RUN`. A rest
   that is not zero is angular momentum that the liquid made or lost by
   itself. Three forms of the solver do that, each by about 1 % of the torque
   that passes through the liquid or more: the viscous force from corrected
   gradients (`viscous = "stress"`), the shifting, and the pressure of a
   liquid under tension. With `viscous = "pairs"`, `shifting = false` and
   `tension = 0.0` the rest is zero to 0.05 %; the wall torques of such a run
   are worse, so these are settings for checking a budget, not for a result
   ([step 40](../requirements/step40-sph.md#findings-of-s13)).
7. Switch a stand-in rule off to see what it does to the shares, without
   changing the code:

   ```toml
   [sph.rules]
   passing = false    # D606; also: holds (D607), thin (D611), foam (D608)
   ```
8. The tables cost 1 to 3 % of a run on the CPU threads with 2 mm at the teeth
   of the gear; on a GPU they can cost much more (32 % with 1 mm on an RTX 2080
   before the speed-up of 2027-01-01, not measured since). `[output] loads =
   false` leaves all three out, `gaps = false` only the count of the empty
   spaces. The restart file is the same bytes with and without them.
9. The check of the feature: `python3 tools/check/sph_loads.py` (still water,
   rotating cylinders, the water column, a sealed air space, a drum with bars,
   three 3D cases, the same bytes, the cost; `--backend cuda` on an NVIDIA
   GPU).
<a id="sph-flow-laws"></a>
## 672. Give particles a flow law: pastes, and liquids that thin

1. Put the law in place of `viscosity`. The keys are those of
   `[materials.<name>.rheology]` of a flow case:

   ```toml
   [sph]
   walls = "no-slip"
   # viscous = "implicit"     # the default with a law

   [fluid]
   density = 2000.0

   [fluid.rheology]
   model = "herschel_bulkley"  # or casson, power_law, cross, carreau_yasuda, cross_wlf
   yield_stress = 20.0         # Pa
   consistency = 3.0           # Pa s^n
   index = 1.0
   ```

2. A law that follows the temperature (`shift`, `cross_wlf`) reads the
   `temperature` of `[fluid]` (K).
3. A plain thick liquid, honey or syrup, keeps its `viscosity` and takes
   `viscous = "implicit"`. The run then costs about twice as much for each
   step, but the steps are as long as those of water.
4. Give `sph.max_speed` when you know it: the speed of sound is ten times
   that, and the default, twice the speed of free fall over the height of the
   liquid, is high for a paste.
5. Below the yield stress the paste creeps with the viscosity τ_y m; raise
   `regularisation` (m, default 1000 s) for a run of more than some minutes.
6. Look at the fields `viscosity` and `shear_rate` of the particle files,
   and at `friction_iterations` of the summary: some five in a flow, some
   twenty in a paste that comes to rest.
7. Check the solver: `python3 tools/check/sph_flow_laws.py`.

**Limits.** On the CPU, not for particles inside a finite-volume flow. The
law takes the shear rate and the temperature; its pressure is 1 atm.

([gallery 672](../gallery/particles.md#sph-flow-laws))

<a id="pour-both-solvers"></a>
## 670. Pour a liquid onto a surface with both solvers

1. Write a pour file: `[pour]` with the `resolution`, the `region` and the
   `end`, one `[materials.<name>]`, one or more `[[nozzle]]` and the
   `[target]` ([keys](../cases/pour.md)).
2. Take the resolution from the nozzle: at least 8 particles or cells across
   an opening to see the pour, 20 to compare numbers.
3. Give every flow a soft start and a soft stop, a ramp of some hundredths
   of a second.
4. Look at the cases first, without a run:

   ```sh
   echo '{"pour": "my_pour.toml", "out": "plan"}' | foehn call pour.plan --input -
   ```

5. Run it, one solver or both (`solvers = ["particles", "vof"]`):

   ```sh
   echo '{"pour": "my_pour.toml", "out": "pour"}' | foehn call pour.run --input -
   ```

6. Read `pour.csv`: a row per solver and time with the mass poured, the
   covered area, its radius, the height and the load on the target.
7. What only one solver knows goes into `[native.particles]` or
   `[native.vof]`, with the keys of its own case.
8. Check the tools: `python3 tools/check/pour.py`.

**Which solver?** Particles for several liquids and thin threads. The
mesh where the air matters or the pool is thin, and for a second opinion. Both take nozzles at any place, tilted and on a path.

([gallery 670](../gallery/particles.md#pour-both-solvers))

<a id="sph-temperature"></a>
## 674. Give particles a temperature: a cold plate, air, friction

1. Give the liquid its heat data and the temperature it starts with. A
   section `[energy]`, also an empty one, turns the temperature on:

   ```toml
   [fluid]
   density = 1400.0
   conductivity = 0.36     # W/(m K)
   specific_heat = 2900.0  # J/(kg K)
   temperature = 313.15    # K

   [energy]
   ```

2. Say what every wall does: `temperature` (K), or `heat_flux` (W/m²), or
   `heat_transfer_coefficient` with `ambient_temperature`. A wall without
   any of them lets no heat through.
3. For the free surface add `[energy.surface]` with
   `heat_transfer_coefficient`, `ambient_temperature` and `emissivity`.
4. A nozzle pours at the temperature of its liquid; `temperature` in
   `[[nozzle]]` gives it its own.
5. To let the liquid stiffen in the cold, give its law a `shift`:
   `"arrhenius"` with `activation_energy` (J/mol) and
   `reference_temperature`, or `"wlf"`, or the law `cross_wlf`. Without a
   shift the temperature goes along and changes nothing.
6. Make the particles small enough for the cold layer, which is about
   √(π a t) thick with a = k/(ρ c): honey 0.9 mm after 3 s, so 0.25 mm, not
   1 mm.
7. Friction warms a thick liquid that is stirred or pumped:
   `[energy] viscous_heating = true` adds that heat. A pour does not need it.
8. Look at `temperature` in the particle files, and in `sph.csv` at the
   lowest, mean and highest temperature and at the heat flows of the walls.
9. Check the solver: `python3 tools/check/sph_heat.py`.

**Limits.** On the CPU, with constant density, not for particles inside a
finite-volume flow.

([gallery 674](../gallery/particles.md#sph-temperature))

<a id="sph-wall-slip"></a>
## 687. Let a thick liquid slide along a wall

1. Put the friction below the wall it belongs to:

   ```toml
   [[wall]]
   name = "slope"
   shape = "box"
   lower = [-0.05, -0.02, 0.0]
   upper = [0.3, 0.0, 0.0]

   [wall.slip]
   friction = 490.5           # beta (Pa s/m): the stress is beta times the speed
   ```

2. Find β from a test: the stress at the wall over the speed along it. Or
   from a slip length b that you know: β = μ/b.
3. Walls without the table hold the liquid. With `[sph] walls = "slip"` they
   let it slide freely.
4. Leave `sph.viscous` out: the viscous step is implicit by itself. A flow law
   (`[fluid.rheology]`) goes with it.
5. Take 16 particles across a gap when the slip length is a tenth of it or
   less; with a slip length as wide as the gap three are enough.
6. Read `<wall>_slip_speed`, `<wall>_wetted` and `<wall>_friction_tz` in
   `sph.csv`. In a steady flow the sum of `<wall>_friction_power` is that of
   `<wall>_slip_heat` and `viscous_heat`: a quick check of a run.
7. Check the solver: `python3 tools/check/sph_slip.py`.

**Limits.** A constant friction, on the CPU, without `[energy]`, `[fluids]`,
`[[nozzle]]`, `[[refine]]` and not inside a finite-volume flow: `SPH008` names
what does not go with it. A friction that follows a power law is in the finite
volumes so far.

([gallery 687](../gallery/particles.md#sph-wall-slip))
<a id="pour-honey-paste"></a>
## 679. Pour honey or cement paste onto a surface of your own

1. Write the material. Honey is a viscosity:

   ```toml
   [materials.honey]
   density = 1400.0
   viscosity = 5.0      # Pa s at 30 to 35 °C, about 10 at 25 °C
   ```

   Cement paste has a yield stress, from a rheometer:

   ```toml
   [materials.paste]
   density = 2100.0
   [materials.paste.rheology]
   model = "herschel_bulkley"
   yield_stress = 15.3  # Pa
   consistency = 0.83   # Pa s^n
   index = 0.99
   ```

2. Give the surface as a closed STL file, with `scale = 1.0` when it is in
   metres:

   ```toml
   [target]
   shape = "surface"
   file = "two_hills.stl"
   scale = 1.0
   ```

   `foehn call mesh.surface` tells whether it is closed.
3. Move the nozzle with `path = [[t, x, y, z], ...]`. Keep its opening above
   the liquid at all times.
4. Take a resolution with at least 8 particles or cells across the nozzle and
   4 across the pool at rest. How high a paste stands:
   h = √(2B (L − x)) + (π/2) B with B = τ₀ / (ρ g) and the half width L. A
   slot that is shut lets go of a paste late: pour low over the pool and lift
   the slot on its `path` afterwards, as in `paste_pool.toml`.
5. Run both solvers and look whether they agree (`pour.json`). Where they do
   not, refine before you believe one of them.
6. Check the tools: `python3 tools/check/pour_spread.py`.

([gallery 679](../gallery/particles.md#pour-honey-paste))

<a id="particle-film"></a>
## 695. Choose the settings of a particle run for a film

1. Start from the case of the film that is nearest to yours, in
   `examples/applications/particle_film/`: `gears.toml` (turning walls in an
   oil bath), `honey.toml` (nozzles into vessels), `fan_housing.toml` (a
   nozzle on a path) or `paste.toml` (a plate that presses). `shapes.py`
   writes the STL files they need and shows how to make your own.
2. Run it coarse first, with twice the `spacing`: 8 times fewer particles and
   larger steps. Look at the pictures before you refine.
3. Take `start = "lattice"` for a large filling of a simple shape. `"packed"`
   fits round walls better and takes much longer to start.
4. Set `max_speed` to the speed of the fastest wall or stream, not much higher:
   the time step follows it. If a thick liquid stops with `SPH003`, lower
   `time.courant`, for honey to 0.25.
5. Write the particles often enough that nothing moves far between two files,
   with `output.particles_every`. For gears a tooth must move less than half
   a tooth pitch from one picture to the next, else the gears seem to turn
   backwards.
6. A run of hours should write `output.restart_every`.
7. Say with the film what is computed and what is drawn.

([gallery 695](../gallery/particles.md#particle-film))
