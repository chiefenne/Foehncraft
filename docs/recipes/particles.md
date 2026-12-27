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

---

<a id="sph-run"></a>
## 471. Run a liquid as particles

1. Write the case: the spacing, the liquid, the shapes it fills and the
   walls. No mesh is needed.

   ```toml
   case_format = "sph-0.1"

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
shape = "stl"
file = "gear.stl"
scale = 0.001             # the file is in mm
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
4. Do not take the number for the loss of a gearbox: the oil leaves the
   teeth and the torque is about a fifth to a seventh of the fit of measured ones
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
   pass today**: with 1 mm the torque is 56 % low at 1000 rpm and 45 % low at
   3000 rpm ([gallery 499a](../gallery/particles.md#sph-gear)), so do not
   take the loss of a gearbox from these runs.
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
2. The runs are long, hours on a GPU at the high speeds, since the time step
   falls with the speed. Stop the command with Ctrl-C when the machine is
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
