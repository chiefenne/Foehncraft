# Particles without a mesh

Part of the [Recipes](../recipes.md): liquids as particles (smoothed particle hydrodynamics, L56, crate `foehncraft-sph`). A particle case is its own TOML file ([keys](../cases/sph.md#particle-case-file-keys)), run through the tool registry.

| # | Recipe |
|---|---|
| 471 | [Run a liquid as particles](#sph-run) |
| GNUM | [Put fine particles where they are needed](#sph-refine) |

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
## GNUM. Put fine particles where they are needed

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
